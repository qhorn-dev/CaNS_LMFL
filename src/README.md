# CaNS · src_final

Cette version part de `src_ibm` et garde le schéma d’advection récent de CaNS.
Elle réimpose la vitesse normale du replay à l’entrée au restart, avant le
premier sous-pas Runge–Kutta. La vitesse normale de sortie issue du checkpoint
est conservée et sert à reconstruire le halo extérieur, comme après la
projection. L’IBM reste optionnel. Voir [README_IBM.md](README_IBM.md) pour
la géométrie, ses limites et sa visualisation.

## Lancer un cas

[input.nml](input.nml) est un petit canal autonome et présente tous les blocs
d’entrée. Les options de replay, de record et d’IBM s’activent séparément.
Pour un build GPU, utiliser ce dossier comme sources du Makefile CaNS du
cluster. Si le Makefile énumère les fichiers explicitement, inclure
`inlet_record.f90` après `plan.f90` et avant `main.f90`, ainsi que les modules
IBM/replay et `inlet_async.c` de la version de départ. Le build CPU local est
disponible avec `tools/build_cpu.py` et une installation de 2DECOMP compatible.

Pour migrer un run MN5 existant, partir de son input et de son `fld.bin`. Garder
`io_backend='mpiio'`, la précision du calcul, `is_simple_writing`, le maillage
et les paramètres du replay (y compris `inlet_time_offset`). Un checkpoint
contient le temps et l’itération absolus. Vérifier la reprise dans un autre
répertoire avant de changer l’exécutable de production. Le schéma d’advection
récent peut donner une trajectoire différente sur le même checkpoint.

## Enregistrer plusieurs plans

```fortran
&save_plans
  is_inlet_record = T
  x0 = 20., 32.5, 55.
  save_freq = 500
/
```

`x0` est une liste de 1 à 128 positions physiques en x, dans les mêmes unités que
`l`. Chaque position dans `[0,Lx]` est associée à la face de `u` enregistrable
la plus proche, d’indice `ix0 = max(1,min(ng(1),nint(x0/dx)))`. Avec la grille
décalée, `u` est à `ix0*dx`, la deuxième vitesse normale `um` est à
`(ix0-1)*dx` et `v,w,p` sont à `(ix0-0.5)*dx`. Il n’y a pas d’interpolation
spatiale. La correspondance est affichée au démarrage et le code refuse deux
positions qui arrondissent au même indice. Les anciens inputs avec un seul
`ix0` et l’alias `&save_inlet` restent acceptés.

Chaque position produit ses propres fichiers `it<début>_<fin>_<ix0>.bin`
(`CANSINL2`) dans le répertoire du run. On collecte à chaque pas et on écrit aux
multiples de `save_freq`. Si le restart tombe en milieu de bloc, le premier
fichier ne contient que les itérations réellement collectées depuis la reprise.
Un arrêt avant la prochaine échéance ne publie pas de fichier pour ce bloc.
Pour la conversion NetCDF, sélectionner l’indice affiché avec `--ix0` et mettre
les NetCDF de chaque position dans un dossier de replay distinct. Voir
[le guide de conversion](tools/inlet_conversion.txt).

L’historique est en float32 dans le format disque dès la collecte. Les rangs
qui possèdent un plan stockent environ `5*4*ny_local*nz_local*save_freq` octets
d’historique CPU par plan. Le GPU ne garde qu’une image de chaque plan local
et transfère uniquement ces plans. Les plans d’une même tranche x partagent
un communicateur MPI et s’écrivent successivement. Aucune copie de tout
l’historique n’est nécessaire pour l’écriture. Réduire `save_freq` réduit la
RAM et la taille de chaque fichier, tandis que le volume total reste
proportionnel au nombre de positions et de pas enregistrés.

Les régressions CPU de la reprise et de l’enregistrement se lancent avec
`CANS_IBM_EXE=/chemin/cans python3 tests/check_ibm_solver.py` et
`CANS_TEST_EXE=/chemin/cans python3 tests/check_multi_record.py`.
