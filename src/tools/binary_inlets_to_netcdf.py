#!/usr/bin/env python3
r"""Convertir les inlets CANSINL2 en un NetCDF par variable, sans tout charger.

Exemple (bornes inclusives, même à l'intérieur d'un fichier binaire) :
  python3 binary_inlets_to_netcdf.py cans-6130554.out \
      --input-dir /chemin/inlets_bin --output-dir /chemin/inlets_nc \
      --first 340001 --last 348000

Dépendances : python3 -m pip install numpy netCDF4
Les temps d'origine sont conservés, sans interpolation ni remise à zéro.
"""

import argparse
from dataclasses import dataclass
import math
import os
from pathlib import Path
import re
import struct
import tempfile

import numpy as np
from netCDF4 import Dataset


FIELDS = ("u", "um", "v", "w", "p")
LONG_NAMES = {
    "u": "u(ix0,j,k)", "um": "u(ix0-1,j,k)",
    "v": "v(ix0,j,k)", "w": "w(ix0,j,k)", "p": "p(ix0,j,k)",
}
FILENAME = re.compile(r"it(\d+)_(\d+)_(\d+)\.bin\Z")
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?"
STEP_TIME = re.compile(r"Time\s+step\s*#\s*(\d+)\s+Time\s*=\s*(" + NUMBER + r")(?![\w.+-])", re.I)


@dataclass(frozen=True)
class BinaryInlet:
    path: Path
    ny: int
    nz: int
    records: int
    ix0: int
    first: int
    last: int
    endian: str


def read_header(path):
    """32 octets : CANSINL2 + 6 int32, puis 5 champs float32 (y,time,z)."""
    match = FILENAME.fullmatch(path.name)
    if match is None:
        raise ValueError(f"nom de fichier inlet non reconnu : {path}")
    expected_name = tuple(map(int, match.groups()))
    with path.open("rb") as stream:
        header = stream.read(32)
    if len(header) != 32 or header[:8] != b"CANSINL2":
        raise ValueError(f"{path} : en-tête CANSINL2 de 32 octets attendu")
    for endian in ("<", ">"):
        ny, nz, records, ix0, first, last = struct.unpack(endian + "6i", header[8:])
        if min(ny, nz, records, ix0, first) <= 0 or last - first + 1 != records:
            continue
        if (first, last, ix0) != expected_name:
            continue
        expected_bytes = 32 + 5 * ny * nz * records * 4
        if path.stat().st_size != expected_bytes:
            raise ValueError(f"{path} : taille {path.stat().st_size} octets, "
                             f"{expected_bytes} attendus (fichier tronqué ou format différent)")
        return BinaryInlet(path, ny, nz, records, ix0, first, last, endian)
    raise ValueError(f"{path} : en-tête invalide ou incompatible avec le nom du fichier")


def select_files(directory, first, last, ix0=None):
    if first < 1 or last <= first:
        raise ValueError("la plage doit contenir au moins deux itérations positives (first < last)")
    if not directory.is_dir():
        raise ValueError(f"répertoire binaire introuvable : {directory}")
    candidates = []
    for path in directory.glob("it*_*.bin"):
        match = FILENAME.fullmatch(path.name)
        if match is None:
            continue
        begin, end, plane = map(int, match.groups())
        if end >= first and begin <= last and (ix0 is None or ix0 == plane):
            candidates.append(path)
    if not candidates:
        raise ValueError("aucun fichier binaire ne couvre la plage demandée")
    files = sorted((read_header(path) for path in candidates), key=lambda f: f.first)
    if len({f.ix0 for f in files}) != 1:
        raise ValueError("plusieurs plans ix0 trouvés ; préciser --ix0")
    if len({(f.ny, f.nz) for f in files}) != 1:
        raise ValueError("les dimensions Y/Z diffèrent entre les fichiers")
    expected = first
    for item in files:
        begin, end = max(first, item.first), min(last, item.last)
        if begin != expected:
            reason = "itérations manquantes" if begin > expected else "chevauchement de fichiers"
            raise ValueError(f"{reason} près de l'itération {expected} : {item.path}")
        expected = end + 1
    if expected != last + 1:
        raise ValueError(f"itérations manquantes : {expected} à {last}")
    return files


def read_times(output_log, first, last):
    """Lire les lignes réelles de fin de pas ; ne jamais déduire un dt constant."""
    times = np.full(last - first + 1, np.nan, dtype=np.float64)
    with output_log.open("r", encoding="utf-8", errors="replace") as stream:
        for line_number, line in enumerate(stream, 1):
            for match in STEP_TIME.finditer(line):
                iteration = int(match.group(1))
                if not first <= iteration <= last:
                    continue
                value = float(match.group(2).replace("D", "E").replace("d", "e"))
                index = iteration - first
                if not math.isfinite(value):
                    raise ValueError(f"{output_log}:{line_number} : temps non fini")
                if not np.isnan(times[index]) and times[index] != value:
                    raise ValueError(f"{output_log}:{line_number} : plusieurs temps différents "
                                     f"pour l'itération {iteration} (journaux de reprises mélangés ?)")
                times[index] = value
    missing = np.flatnonzero(np.isnan(times))
    if missing.size:
        examples = ", ".join(str(first + int(i)) for i in missing[:8])
        raise ValueError(f"{missing.size} temps absents de {output_log}, itérations : {examples}")
    if np.any(np.diff(times) <= 0):
        raise ValueError("les temps sélectionnés doivent être strictement croissants")
    return times


def read_tile(stream, item, field, y0, rows, t0, steps, z0, columns):
    """Le writer MPI stocke z en premier, puis time, puis y, puis variable."""
    dtype = np.dtype(item.endian + "f4")
    field_start = 32 + field * item.ny * item.records * item.nz * 4

    def read_at(y, t, z, count):
        offset = field_start + ((y * item.records + t) * item.nz + z) * 4
        stream.seek(offset)
        values = np.fromfile(stream, dtype=dtype, count=count)
        if values.size != count:
            raise ValueError(f"lecture incomplète : {item.path}")
        return values

    if columns == item.nz and steps == item.records:
        return read_at(y0, 0, 0, rows * steps * columns).reshape(rows, steps, columns)
    data = np.empty((rows, steps, columns), dtype=dtype)
    for j in range(rows):
        if columns == item.nz:
            data[j] = read_at(y0 + j, t0, 0, steps * columns).reshape(steps, columns)
        else:
            for t in range(steps):
                data[j, t] = read_at(y0 + j, t0 + t, z0, columns)
    return data


def write_variable(path, name, files, times, first, last, output_log, memory_mb):
    ny, nz = files[0].ny, files[0].nz
    # Reserve room for source, a read buffer, transpose/endian conversion and
    # finite-value checking. NetCDF/HDF5 and Python have additional overhead.
    max_values = max(1, int(memory_mb * 1024**2) // 12)
    with Dataset(path, "w", format="NETCDF4", clobber=False) as target:
        target.setncatts({
            "title": "CaNS recorded inlet", "binary_format": "CANSINL2",
            "source_output": str(output_log.resolve()),
            "source_files": "\n".join(f.path.name for f in files),
            "ix0": files[0].ix0, "first_iteration": first, "last_iteration": last,
            "time_origin": "Original simulation time, unchanged from output log",
        })
        for dim, size in (("time", len(times)), ("y", ny), ("z", nz)):
            target.createDimension(dim, size)
        time = target.createVariable("time", "f8", ("time",))
        time.long_name = "Simulation time from CaNS output"
        time[:] = times
        iteration = target.createVariable("iteration", "i8", ("time",))
        iteration[:] = np.arange(first, last + 1, dtype=np.int64)
        for dim, size in (("y", ny), ("z", nz)):
            coordinate = target.createVariable(dim, "i4", (dim,))
            coordinate.long_name = f"Fortran {dim.upper()} grid index (not a physical coordinate)"
            coordinate[:] = np.arange(1, size + 1, dtype=np.int32)
        # Source slabs contain many times for a few Y rows. Keep each Y row
        # independent in HDF5 so successive slabs do not rewrite large chunks.
        variable = target.createVariable(name, "f4", ("time", "y", "z"),
                                         chunksizes=(min(32, len(times)), 1, min(nz, 2048)),
                                         fill_value=False)
        variable.long_name = LONG_NAMES[name]
        variable.coordinates = "time y z"
        variable.set_var_chunk_cache(size=1024**2, nelems=1009, preemption=0.75)
        field = FIELDS.index(name)
        for item in files:
            begin, end = max(first, item.first), min(last, item.last)
            steps_total = end - begin + 1
            columns = min(nz, max_values)
            steps = min(steps_total, max_values // columns)
            rows = min(ny, max_values // (columns * steps))
            print(f"  {name} : {item.path.name}, itérations {begin}–{end}", flush=True)
            with item.path.open("rb") as stream:
                for y0 in range(0, ny, rows):
                    nr = min(rows, ny - y0)
                    for t in range(0, steps_total, steps):
                        nt = min(steps, steps_total - t)
                        for z0 in range(0, nz, columns):
                            nc = min(columns, nz - z0)
                            raw = read_tile(stream, item, field, y0, nr,
                                            begin - item.first + t, nt, z0, nc)
                            block = np.ascontiguousarray(raw.transpose(1, 0, 2), dtype=np.float32)
                            if not np.isfinite(block).all():
                                raise ValueError(f"{item.path} : NaN/Inf dans {name}, "
                                                 f"bloc commençant à l'itération {begin + t}")
                            out_t = begin - first + t
                            variable[out_t:out_t + nt, y0:y0 + nr, z0:z0 + nc] = block
                            del raw, block


def convert(output_log, input_dir, output_dir, first, last, ix0=None,
            variables=FIELDS, memory_mb=64, dry_run=False):
    output_log, input_dir, output_dir = map(Path, (output_log, input_dir, output_dir))
    if not math.isfinite(memory_mb) or memory_mb <= 0:
        raise ValueError("--memory-mb doit être strictement positif et fini")
    if not variables or len(set(variables)) != len(variables) or any(v not in FIELDS for v in variables):
        raise ValueError("variables uniques attendues parmi : u um v w p")
    files = select_files(input_dir, first, last, ix0)
    times = read_times(output_log, first, last)
    outputs = [output_dir / f"inlet_{name}_it{first}_{last}_{files[0].ix0}.nc" for name in variables]
    for path in outputs:
        if path.exists():
            raise FileExistsError(f"la sortie existe déjà : {path}")
    data_bytes = len(variables) * len(times) * files[0].ny * files[0].nz * 4
    print(f"{len(files)} binaires, plan ix0={files[0].ix0}, "
          f"Y×Z={files[0].ny}×{files[0].nz}, {len(times)} instants", flush=True)
    print(f"Temps : {times[0]:.17g} → {times[-1]:.17g} (origine conservée)", flush=True)
    print(f"Données NetCDF : environ {data_bytes / 1024**3:.2f} Gio, hors métadonnées ; "
          f"budget des blocs Python : {memory_mb:g} Mio", flush=True)
    for path in outputs:
        print(f"Sortie : {path}", flush=True)
    if dry_run:
        print("Vérification terminée ; aucune donnée convertie.", flush=True)
        return outputs
    output_dir.mkdir(parents=True, exist_ok=True)
    published = []
    try:
        # Stage files with a .part suffix so a concurrent replay cannot discover
        # unfinished NetCDF files. Hard links publish without copying or replacing.
        with tempfile.TemporaryDirectory(prefix=".inlet-conversion-", dir=output_dir) as tmp:
            staged = []
            for name, path in zip(variables, outputs):
                temporary = Path(tmp) / (path.name + ".part")
                write_variable(temporary, name, files, times, first, last, output_log, memory_mb)
                staged.append(temporary)
            for temporary, path in zip(staged, outputs):
                os.link(temporary, path)
                published.append(path)
    except BaseException:
        for path in published:
            path.unlink(missing_ok=True)
        raise
    print("Conversion terminée.", flush=True)
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output_log", type=Path, help="journal texte du calcul (output / .out)")
    parser.add_argument("--input-dir", type=Path, default=Path("."), help="dossier des .bin (défaut : .)")
    parser.add_argument("--output-dir", type=Path, default=Path("inlets_netcdf"), help="dossier des NetCDF")
    parser.add_argument("--first", type=int, required=True, help="première itération incluse")
    parser.add_argument("--last", type=int, required=True, help="dernière itération incluse")
    parser.add_argument("--ix0", type=int, help="plan à sélectionner si plusieurs ix0 sont présents")
    parser.add_argument("--variables", nargs="+", choices=FIELDS, default=FIELDS,
                        help="champs à convertir (défaut : u um v w p ; relecture : u v w)")
    parser.add_argument("--memory-mb", type=float, default=64,
                        help="budget des blocs Python en Mio, hors NetCDF/HDF5 (défaut : 64)")
    parser.add_argument("--dry-run", action="store_true", help="vérifier fichiers/temps et afficher les sorties sans convertir")
    args = parser.parse_args()
    try:
        convert(**vars(args))
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f"Erreur : {error}\n")


if __name__ == "__main__":
    main()
