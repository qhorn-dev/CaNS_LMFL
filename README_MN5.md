# CaNS-final sur MareNostrum 5

Ce dépôt part du tag officiel [CaNS v4.3.0](https://github.com/CaNS-World/CaNS/releases/tag/v4.3.0).
Le dossier `src/` contient notre version avec IBM optionnel, reprise du replay
et enregistrement de plusieurs positions. Le fichier `src/input.nml` reprend
celui de `src_final`. Voir [les options de simulation](src/README.md).

Les sources des quatre dépendances sont déjà présentes dans `dependencies/`.
cuDecomp est à la révision `73121159fec42eb9144dfed9159e53fde6603fca` du tag
officiel. Cette révision fournit `CUDECOMP_TRANSPOSE_COMM_NVSHMEM_SM`, requis
par les sources CaNS. Le profil MN5 conserve NVSHMEM désactivé à la compilation,
comme dans l'ancienne configuration MN5. Utiliser un backend MPI dans l'input.

## Compiler sur MN5 ACC

Transférer le dossier entier dans un nouveau répertoire sur MN5. Charger le même
environnement NVHPC/MPI, CUDA et NetCDF-Fortran que celui du run MN5.
`mpifort` doit utiliser NVFORTRAN et `nf-config` doit pointer sur le NetCDF
Fortran compilé avec cette chaîne. Le Makefile accepte aussi
`NF_CONFIG=/chemin/vers/nf-config`.

Depuis la racine du dossier transféré :

```bash
CMAKE_BUILD_PARALLEL_LEVEL=4 make BUILD_CONFIG_FILE=build.mn5.conf libs
make -j4 BUILD_CONFIG_FILE=build.mn5.conf
```

Le profil cible les H100 (`cc90`) et compile CaNS en double précision.
L'exécutable est copié dans `run/cans`. Pour installer l'input d'exemple dans
ce même dossier, lancer `make BUILD_CONFIG_FILE=build.mn5.conf run`. Ce dernier
appel copie `src/input.nml` sur `run/input.nml`. Pour reprendre un calcul de
production, utiliser l'input du run et son checkpoint depuis un répertoire
séparé.

Si la même copie a déjà servi pour un build avec un autre compilateur,
nettoyer les bibliothèques et les objets avec le profil de ce build avant
de compiler avec le nouveau profil. Compiler les bibliothèques sur la machine
cible afin que les modules Fortran et bibliothèques correspondent à son
compilateur et à son MPI.

## Compiler sur CPU

Avec GNU Fortran, MPI, FFTW et NetCDF-Fortran chargés :

```bash
make libs
make -j4
make run
```
