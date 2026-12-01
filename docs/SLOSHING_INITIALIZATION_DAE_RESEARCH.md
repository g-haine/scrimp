# Sloshing tank — initialisation DAE générique `algebraic`

## Motivation

L'initialisation historique `pseudo` avance le système pendant
une petite durée fictive `dt_init=dt**2`. Cette opération modifie
les coefficients différentiels prescrits : nos archives donnaient
`v(0)/dt**2 ≈ -1,50824e-4` pour le maillage `h=0,1`.

La bonne correction est **dans SCRIMP**, pas dans les équations
particulières du réservoir : l'initialiseur `algebraic` est désormais
étendu aux DAE non linéaires et aux contraintes de bord différentiées,
sous les limites de qualification indiquées ci-dessous.

## Algorithme

Le système général est `F(t,z,zdot)=M(z)zdot+R(t,z)=0`,
avec `z=(x,a)` et `x(0)=x0` prescrit. L'initialiseur :

1. conserve exactement `x0` et projette `a0` sur `F_a(t0,x0,a,0)=0` ;
2. détermine les noyaux gauche `W` et droit `V` de
   `J_aa = ∂F_a/∂a` par SVD ;
3. résout le système général d'accélération/réaction

   ```text
   [ M_dd       J_da V ] [xdot] = [-F_d]
   [ Wᵀ J_ad     0   ] [ eta]   [-Wᵀ ∂t F_a]
   ```

4. reconstitue un taux algébrique compatible, vérifie les
   contraintes différentiées et le **vrai résidu complet IFunction**.

Aucun nom de variable, élément fini ou mur propre au réservoir
ne figure dans cet algorithme.

## Limites de qualification

- L'ancienne voie `algebraic` **linéaire et MPI distribuée** est
  conservée intégralement.
- La nouvelle voie utilise un solveur de rang dense avec
  `MPI=1` et, par défaut, au maximum **512 degrés de liberté**.
- Elle vise les DAE semi-explicites d'indice 1/2 dont le système
  différentié est régulier. Les autres cas sont **rejetés explicitement**.
- Pas de pseudo-pas silencieux et pas de modification des
  états différentiels initiaux.
- Cela ne prouve pas l'absence de défaut énergétique dans le
  schéma CN ; la convergence temporelle reste une expérience distincte.

## Validation

Le calcul natif court à `h=0,25` a détecté **deux contraintes cachées**,
retrouvé les réactions physiques
`Y_L ≈ 0,0030077194`, `Y_R ≈ 0,0005509445`, et obtenu
`||IFunction(t0,z0,zdot0)||₂ ≈ 1,3e-13`.
La solution est identique à l'ancienne initialisation analytique
spécifique au réservoir à environ `1e-13` près.
Le code spécifique a été retiré de `sandbox/sloshing_tank.py`.

## Commandes

Depuis le Dev Container après mise à jour Git :

```bash
python tests/test_sloshing_generic_algebraic_init.py

python sandbox/sloshing_tank.py \
  --walls closed --initialization algebraic \
  --mode solve --scheme cn \
  --mesh-size 0.1 --time-step 0.0005 \
  --save-step 0.0005 --final-time 1 \
  --output-dir outputs/sloshing_tank/closed_1s_algebraic
```

Comparer à la référence `closed_1s_dt0005` (`pseudo`),
sans écraser les données historiques.
