#!/usr/bin/env python3
"""Copy the first N time records without loading the complete NetCDF.

Example:
  python3 subset_netcdf.py input_u.nc test_u.nc -n 100
Requires netCDF4 (python3 -m pip install netCDF4).
"""
import argparse
from itertools import product
from math import prod
from pathlib import Path

from netCDF4 import Dataset


def copy_first_records(input_path, output_path, records=100, memory_mb=32,
                       time_dim="time", block_steps=1):
    """Bound each Python data block; NetCDF/HDF5 also uses internal buffers."""
    input_path, output_path = Path(input_path), Path(output_path)
    if records < 1 or memory_mb <= 0 or block_steps < 1:
        raise ValueError("n, memory-mb et block-steps doivent être positifs")
    if input_path.resolve() == output_path.resolve():
        raise ValueError("les fichiers d'entrée et de sortie doivent être différents")
    if output_path.exists():
        raise FileExistsError(f"la sortie existe déjà : {output_path}")
    budget = int(memory_mb * 1024**2)
    if budget < 8:
        raise ValueError("budget mémoire trop petit")
    created = False
    try:
        with Dataset(input_path, "r") as source:
            if source.groups:
                raise ValueError("ce script attend des variables à la racine, sans groupes")
            if time_dim not in source.dimensions:
                raise ValueError(f"dimension absente : {time_dim}")
            available = len(source.dimensions[time_dim])
            if records > available:
                raise ValueError(f"{records} instants demandés, seulement {available} disponibles")
            for variable in source.variables.values():
                if getattr(variable.dtype, "kind", "O") not in "biufS":
                    raise ValueError(f"type non pris en charge : {variable.name}")
            # Limit retained input chunk caches across all variables. A badly
            # chunked source can still require larger transient HDF5 buffers.
            cache_bytes = max(1024, min(4 * 1024**2,
                                      budget // max(1, len(source.variables))))
            target = Dataset(output_path, "w", format="NETCDF4", clobber=False)
            created = True
            with target:
                target.setncatts({name: source.getncattr(name)
                                  for name in source.ncattrs()
                                  if name != "_NCProperties"})
                for name, dimension in source.dimensions.items():
                    target.createDimension(name, records if name == time_dim else len(dimension))
                for name, variable in source.variables.items():
                    attrs = {key: variable.getncattr(key) for key in variable.ncattrs()}
                    creation = {}
                    if "_FillValue" in attrs:
                        creation["fill_value"] = attrs.pop("_FillValue")
                    # Fixed dimensions, no compression: avoid compression CPU
                    # work and chunk caches in the small output file.
                    output = target.createVariable(name, variable.dtype,
                                                   variable.dimensions, **creation)
                    output.setncatts(attrs)
                    # Copy stored values exactly, including packed/missing data.
                    variable.set_auto_maskandscale(False)
                    output.set_auto_maskandscale(False)
                    variable.set_auto_chartostring(False)
                    output.set_auto_chartostring(False)
                    if variable.chunking() != "contiguous":
                        variable.set_var_chunk_cache(size=cache_bytes, nelems=1009, preemption=0.75)
                    shape = tuple(len(target.dimensions[d]) for d in variable.dimensions)
                    if not shape:
                        output[...] = variable[...]
                        continue
                    if 0 in shape:
                        continue
                    block = list(shape)
                    if time_dim in variable.dimensions and len(shape) > 1:
                        axis = variable.dimensions.index(time_dim)
                        block[axis] = min(records, block_steps)
                    itemsize = variable.dtype.itemsize
                    while prod(block) * itemsize > budget:
                        axis = max(range(len(block)), key=lambda i: block[i])
                        other_bytes = itemsize * prod(block[:axis] + block[axis+1:])
                        block[axis] = max(1, budget // other_bytes)
                    print(f"{name} : copie par blocs de {prod(block)*itemsize/1024**2:.2f} Mio maximum",
                          flush=True)
                    starts = (range(0, size, step) for size, step in zip(shape, block))
                    for origin in product(*starts):
                        selection = tuple(slice(start, min(start+step, size))
                                          for start, step, size in zip(origin, block, shape))
                        data = variable[selection]
                        output[selection] = data
                        del data
        print(f"Créé : {output_path} — {records}/{available} instants, "
              f"{output_path.stat().st_size/1024**2:.1f} Mio", flush=True)
    except BaseException:
        if created:
            output_path.unlink(missing_ok=True)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", type=Path, help="NetCDF source")
    parser.add_argument("output", type=Path, help="nouveau NetCDF, ne doit pas déjà exister")
    parser.add_argument("-n", "--records", type=int, default=100, help="nombre d'instants (défaut : 100)")
    parser.add_argument("--memory-mb", type=float, default=32, help="taille maximale d'un bloc Python en Mio (défaut : 32)")
    parser.add_argument("--block-steps", type=int, default=1, help="instants par bloc avant découpage spatial (défaut : 1)")
    parser.add_argument("--time-dim", default="time", help="dimension temporelle (défaut : time)")
    args = parser.parse_args()
    try:
        copy_first_records(args.input, args.output, args.records, args.memory_mb,
                           args.time_dim, args.block_steps)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f"Erreur : {error}\n")


if __name__ == "__main__":
    main()
