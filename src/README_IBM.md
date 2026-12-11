# Prototype IBM Yang–Balaras : obstacle fixe

Le module IBM de `src_ibm` est repris dans `src_final`. L'IBM est désactivée si le
bloc `immersed_boundary` est absent ou si `is_ibm=F`.

## Activer le cube avec votre replay existant

Conserver votre fichier d'entrée et votre configuration de replay. Ajouter :

```fortran
&immersed_boundary
  is_ibm = T
  ibm_origin = 2.5, 1.75, 0.
  ibm_size   = 0.5, 0.5, 0.5
/
```

Les coordonnées sont physiques, dans les mêmes unités que `l`. `ibm_origin`
est le coin inférieur, `ibm_size` les trois longueurs. Cet exemple convient à
`l=8,4,2` : cube de côté 0.5, centré en Y et posé sur Z=0. Adapter les valeurs à
votre domaine ; le X peut être choisi indépendamment.

Pour choisir automatiquement un cube centré en Y et posé sur Z=0 :

```fortran
&immersed_boundary
  is_ibm = T
/
```

Les valeurs négatives (valeurs par défaut) sélectionnent :

- chaque longueur : `0.15*minval(l)` ;
- coin X : `0.35*l(1)-ibm_size(1)/2` ;
- coin Y : `(l(2)-ibm_size(2))/2` ;
- coin Z : zéro.

Le prototype accepte un pavé rectangulaire, mais pas de rotation, de mouvement,
de sphère ni de surface importée. Pour un obstacle posé au sol, imposer une paroi
inférieure Z stationnaire : `cbcvel(0,3,:)='D'`, `bcvel(0,3,:)=0`. Il faut au moins
deux centres de cellules dans chaque direction dans l'obstacle et deux cellules
de dégagement côté X/Y et sous la frontière supérieure Z. Cela vérifie seulement
la constructibilité ; la résolution nécessaire à une DNS est beaucoup plus exigeante.

Utiliser `nscal=0`, `is_forced=F,F,F` et `is_bulk_forcing_wall_shear=F`.
Le replay, une entrée prescrite et/ou `bforce` restent disponibles. Les scalaires
et les contrôleurs de débit seraient à adapter au volume fluide : leur combinaison
avec l'IBM est donc refusée explicitement dans ce prototype. Éviter de placer
l'obstacle dans la zone de fringe.

Le replay conserve exactement le format et les options de `src`. Il faut fournir
ses propres plans NetCDF compatibles avec la grille Y/Z. Une sortie advective
`A` nécessite toujours `data/u_adv`, comme dans `src`.

## Principe numérique

Référence : J. Yang & E. Balaras, *An embedded-boundary formulation for large-eddy
simulation of turbulent flows interacting with moving boundaries*, JCP 215 (2006),
12–40, https://doi.org/10.1016/j.jcp.2005.10.035.

Il s'agit d'une version simplifiée pour un pavé immobile, reprenant le principe
utilisé dans `CaNS_IBM/src/yb_ibm.f90` :

1. Classifier analytiquement les points de chaque grille décalée U, V, W.
2. Identifier les points fluides voisins du solide (voisinage à six directions).
3. Pour chaque point de forçage, choisir trois donneurs fluides réguliers dans
   le voisinage 3×3×3 et le point le plus proche de la paroi analytique.
4. Précalculer la reconstruction affine 3D avec vitesse nulle sur la paroi.
   Les coordonnées sont mises à l'échelle par le pas local, y compris en Z étiré.
5. À chaque sous-étape RK, après diffusion implicite et mise à jour des halos,
   annuler la vitesse dans le solide et reconstruire les points de forçage.
6. Mettre à jour les halos puis effectuer la projection de pression habituelle.

Les donneurs ne sont jamais des points de forçage ni des points solides. La
reconstruction ne dépend donc pas de l'ordre des mises à jour en place. Les
stencils sont déterminés avec la géométrie globale analytique, puis stockés en
indices locaux, sans indice linéaire global 32 bits ni rassemblement global MPI.
Une couche de halo suffit à ce stencil précis ; les échanges complets existants
sont réutilisés pour ses donneurs aux faces/arêtes des sous-domaines.

Aucun champ 3D de distance ni masque volumique supplémentaire n'est conservé.
Le solide est un bloc de bornes locales ; seules les listes et les trois poids
par point de forçage persistent. Ces listes sont copiées sur GPU via OpenACC.
L'initialisation est CPU ; les opérations répétées de forçage sont sur le GPU
en compilation OpenACC, dans la même queue `async(1)` que le solveur.

## Compilation et essai

Le dossier fourni ne contient pas le Makefile/configurations du dépôt complet
utilisé sur Adastra. Dans une copie de ce dépôt, sélectionner `src_final` comme
répertoire source (si le Makefile expose `SRCS_DIR`, passer `SRCS_DIR=./src_final`),
ou utiliser le contenu de ce dossier comme nouveau `src` dans cette copie.
Faire un nettoyage des objets/modules et régénérer les dépendances avant de
recompiler. Le nouveau fichier `ibm.f90` doit être inclus et compilé avant `main`.
Le générateur `.gen-deps.awk` est fourni avec son droit d'exécution.

Le nouveau module n'appelle ni HIP ni CUDA directement. Il utilise MPI et
OpenACC, et laisse les sélections CPU/hipDecomp/cuDecomp existantes en place.
Les compilations CCE/AMD et NVHPC/NVIDIA doivent encore être vérifiées sur les
machines cibles ; les tests OpenACC locaux utilisent le périphérique CPU.

Un petit cas sans replay est fourni dans `input_cube.nml` : canal périodique X/Y,
parois inférieure et supérieure, profil initial de Poiseuille, diffusion implicite
Z et cube au sol. Il sert à tester l'intégration ; ce n'est pas votre configuration
d'entrée/sortie ni une DNS convergée du cube.

Avec GNU/MPI, NetCDF-Fortran, FFTW et une bibliothèque 2DECOMP déjà compilée avec
le même compilateur, un outil de compilation indépendant du Makefile est fourni :

```bash
python3 src_final/tools/build_cpu.py --decomp /chemin/2decomp-build --output /tmp/cans-ibm
mkdir -p essai_cube/data
cp src_final/input_cube.nml essai_cube/input.nml
cd essai_cube
OMP_NUM_THREADS=1 mpiexec -n 4 /tmp/cans-ibm
```

Ne pas réutiliser les anciens `.mod` et `.o` de `CaNS_IBM` : ils peuvent avoir été
produits par un autre compilateur. Le script ci-dessus utilise un dossier d'objets
temporaire et compile aussi `inlet_async.c`, nécessaire au replay.

## Sorties et limites de ce prototype

- `data/ibm_box.vtk` : surface du pavé, directement ouvrable dans ParaView pour
  la superposer aux champs. Les sorties de vitesse existantes restent disponibles.
- `data/ibm_velocity.out`, aux pas `icheck` : quatre colonnes
  `temps, pas, max_abs_vitesse_dans_solide, max_residu_reconstruction`.
  Les deux maxima sont pris sur les composantes et tous les processus, **après
  projection**. Le second n'est pas une mesure directe de vitesse sur la surface :
  c'est l'écart au stencil de reconstruction aux points de forçage.
- Les checkpoints regroupés et le replay de `src` sont conservés. La géométrie
  est reconstruite à la reprise depuis le fichier d'entrée, pas lue du checkpoint.

La projection incompressible peut réintroduire une vitesse dans le solide et un
écart de reconstruction. Le code ne remet pas artificiellement ces vitesses à
zéro après projection, car cela casserait la contrainte de divergence. Il ne
masque pas non plus le contrôle de divergence existant. Ce prototype ne comprend
pas la correction de pression/masse discutée dans la bibliographie récente.
Sur le petit maillage fourni, les résidus après projection ne sont pas négligeables.
Les visualisations permettent une démonstration ; frottements, efforts et
imperméabilité demandent une étude de convergence avant un usage scientifique.
Aucun calcul de traînée ni modèle de paroi/scalaires n'est fourni.

Tests reproductibles :

```bash
python3 src_final/tests/check_ibm.py
CANS_IBM_EXE=/tmp/cans-ibm python3 src_final/tests/check_ibm_solver.py
```

Le premier vérifie les reconstructions affines, le solide, les donneurs inchangés,
les grilles Z uniformes/étirées, trois répartitions MPI et OpenACC sur CPU, en
simple et double précision. Le second utilise le solveur complet en double :
comparaison de décompositions, reprise de checkpoint, divergence stricte et
replay NetCDF synthétique. Avec `CANS_BASELINE_EXE` pointant sur un exécutable de
`src`, il vérifie aussi l'identité bit à bit lorsque l'IBM est désactivée.

## Visualiser U en 3D avec le pavé

Après une sauvegarde regroupée, depuis le répertoire de simulation :

```bash
python3 /chemin/src_final/tools/visualize_u.py \
  --checkpoint data/fld_0002000.bin --output visu_u
```

Le script demande seulement NumPy et lit `data/geometry.out`, `data/grid.bin`
(ou `grid.out`) et `data/ibm_box.vtk`. La précision du champ sauvegardé est détectée
automatiquement (simple ou double), indépendamment de la précision de calcul.
Il extrait uniquement U, sans charger le checkpoint entier : un Z échantillonné
à la fois. La copie de visualisation est stockée en simple précision.

Le dossier `visu_u` contient `u.xdmf`, `u.bin`, le pavé `ibm_box.vtk`, les métadonnées
`view.json` et un script ParaView `view_u.py`. Copier **tout le dossier** sur le
poste de visualisation. Les coordonnées sont celles de la grille naturelle de U
(`xf,yc,zc`), avec le Z étiré réel. Aucun décalage d'une demi-maille en X n'est ajouté.

Le réglage par défaut limite la vue à huit millions de points (~32 Mo de données
U). Pour la grille 1500×3250×780, le pas d'échantillonnage automatique est de huit
cellules par direction, avec conservation du dernier point de chaque axe. C'est
un échantillonnage ponctuel, sans filtrage ni moyenne : il sert à l'exploration
visuelle, pas à calculer des statistiques ni à analyser les petites échelles.
Pour plus de détails, augmenter `--max-points`, ou imposer par exemple
`--stride 4 4 4` (ce réglage explicite remplace la limite de points).

Avec ParaView sur le poste de visualisation :

```bash
pvpython visu_u/view_u.py --no-render
```

Puis **File > Load State > visu_u/u_scene.pvsm**. La scène contient un volume U
transparent, une coupe verticale traversant le pavé, le contour du domaine et
le solide opaque. `--no-render` évite le dessin explicite, mais certaines versions
de ParaView initialisent quand même un contexte graphique lors de la création
de la vue ; utiliser le poste graphique ou une installation compatible offscreen.

Alternative dans la console Python de ParaView (adapter le chemin) :

```python
p = '/chemin/visu_u/view_u.py'
exec(compile(open(p).read(), p, 'exec'), {'__file__': p, '__name__': '__main__'})
```

Pour enregistrer une image directement :

```bash
pvpython visu_u/view_u.py --screenshot visu_u/u_cube.png
```

`--mode slices` affiche deux coupes natives, sans volume rééchantillonné.
Le mode volume utilise un rééchantillonnage cartésien **uniquement pour le rendu** ;
`--resolution 256` règle sa plus grande dimension. Les fichiers XDMF conservent,
eux, les coordonnées étirées. On peut aussi simplement ouvrir `u.xdmf` et
`ibm_box.vtk` dans l'interface et régler manuellement les représentations.

Si le fichier du pavé manque, on peut fournir ses bornes physiques :

```bash
python3 /chemin/src_final/tools/visualize_u.py --box 20 25 45 55 0 10
```

Test de l'export : `python3 src_final/tests/check_visualize_u.py`. Il vérifie les
checkpoints simple/double, les calculs en simple/double, les endianness,
l'ordre des données, les coordonnées décalées, le Z étiré et la portabilité des
chemins ; un lecteur VTK réel est également utilisé si disponible.
