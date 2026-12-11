#!/usr/bin/env python3
"""Check binary conversion, time association, axis order and failure cleanup.

Run: python3 tests/check_inlet_conversion.py
Requires numpy and netCDF4. Fixtures use explicit scalar packing independently
of the converter, matching plan.f90: component, Y, time, Z (Z fastest).
"""
import contextlib
import importlib.util
import io
from pathlib import Path
import struct
import tempfile
import unittest
import sys

import numpy as np
from netCDF4 import Dataset

TOOL = Path(__file__).resolve().parents[1] / "tools" / "binary_inlets_to_netcdf.py"
SPEC = importlib.util.spec_from_file_location("inlet_conversion", TOOL)
converter = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = converter
SPEC.loader.exec_module(converter)


def value(component, y, iteration, z):
    return component * 10000 + y * 1000 + iteration * 10 + z + .125


class ConversionTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="cans-conversion-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.binary = self.root / "binary"
        self.binary.mkdir()
        self.destination = self.root / "nc"
        self.log = self.root / "output"
        self.times = {i: 16495 + i * .031 + i * i * .0002 for i in range(10, 17)}
        self.write_log()
        self.pack(10, 12)
        self.pack(13, 16)

    def write_log(self):
        lines = ["*** Checkpoint loaded at time = 16495 time step = 9 . ***\n"]
        lines += [f" Time step # {i} Time = {t:.17E}\n".replace("E", "D")
                  for i, t in self.times.items()]
        self.log.write_text("unrelated output\n" + "".join(lines))

    def pack(self, first, last, endian="<", ix0=7, bad_value=False):
        path = self.binary / f"it{first}_{last}_{ix0}.bin"
        with path.open("wb") as stream:
            stream.write(struct.pack(endian + "8s6i", b"CANSINL2", 3, 5,
                                     last - first + 1, ix0, first, last))
            for component in range(5):
                for y in range(1, 4):
                    for iteration in range(first, last + 1):
                        for z in range(1, 6):
                            scalar = value(component, y, iteration, z)
                            if bad_value and component == 4 and iteration == last:
                                scalar = float("nan")
                            stream.write(struct.pack(endian + "f", scalar))
        return path

    def convert(self, **kwargs):
        options = dict(output_log=self.log, input_dir=self.binary,
                       output_dir=self.destination, first=11, last=15)
        options.update(kwargs)
        with contextlib.redirect_stdout(io.StringIO()):
            return converter.convert(**options)

    def check_files(self, outputs, first, last):
        for component, path in enumerate(outputs):
            name = converter.FIELDS[component]
            with Dataset(path) as dataset:
                self.assertEqual(dataset.variables[name].dimensions, ("time", "y", "z"))
                self.assertEqual(dataset.variables[name].dtype, np.dtype("f4"))
                self.assertEqual(dataset.variables["time"].dtype, np.dtype("f8"))
                np.testing.assert_array_equal(dataset["time"][:],
                                              [self.times[i] for i in range(first, last + 1)])
                np.testing.assert_array_equal(dataset["iteration"][:], range(first, last + 1))
                expected = [[[value(component, y, i, z) for z in range(1, 6)]
                             for y in range(1, 4)] for i in range(first, last + 1)]
                np.testing.assert_array_equal(dataset[name][:], expected)
                np.testing.assert_array_equal(dataset["y"][:], [1, 2, 3])
                np.testing.assert_array_equal(dataset["z"][:], [1, 2, 3, 4, 5])
                self.assertEqual(dataset.ix0, 7)

    def test_partial_files_all_fields_and_big_endian(self):
        self.pack(13, 16, endian=">")
        self.check_files(self.convert(), 11, 15)

    def test_full_records_fast_read(self):
        self.check_files(self.convert(first=10, last=16), 10, 16)

    def test_tiny_budget_splits_z_and_time(self):
        self.check_files(self.convert(memory_mb=24 / 1024**2), 11, 15)

    def test_time_tiling_and_selected_velocities(self):
        outputs = self.convert(memory_mb=72 / 1024**2, variables=("u", "v", "w"))
        self.assertEqual(len(outputs), 3)
        for path, name, component in zip(outputs, ("u", "v", "w"), (0, 2, 3)):
            with Dataset(path) as dataset:
                self.assertEqual(dataset[name][3, 2, 4], value(component, 3, 14, 5))

    def test_dry_run_creates_nothing(self):
        self.assertEqual(len(self.convert(dry_run=True)), 5)
        self.assertFalse(self.destination.exists())

    def test_missing_and_conflicting_times(self):
        del self.times[13]
        self.write_log()
        with self.assertRaisesRegex(ValueError, "temps absents.*13"):
            self.convert()
        self.assertFalse(self.destination.exists())
        self.times[13] = 17000.
        self.write_log()
        with self.assertRaisesRegex(ValueError, "strictement croissants"):
            self.convert()
        with self.log.open("a") as stream:
            stream.write("Time step # 11 Time = 0.1\n")
        with self.assertRaisesRegex(ValueError, "plusieurs temps différents"):
            self.convert()

    def test_identical_repeated_log_lines(self):
        with self.log.open("a") as stream:
            stream.write(f"Time step # 11 Time = {self.times[11]:.17g}\n")
        self.convert(dry_run=True)

    def test_existing_output_preserved(self):
        self.destination.mkdir()
        existing = self.destination / "inlet_v_it11_15_7.nc"
        existing.write_bytes(b"existing data")
        with self.assertRaises(FileExistsError):
            self.convert()
        self.assertEqual(existing.read_bytes(), b"existing data")
        self.assertEqual(list(self.destination.iterdir()), [existing])

    def test_late_nan_cleans_all_staged_files(self):
        self.pack(13, 16, bad_value=True)
        with self.assertRaisesRegex(ValueError, "NaN/Inf dans p"):
            self.convert(last=16)
        self.assertEqual(list(self.destination.iterdir()), [])

    def test_bad_header_and_truncated_file(self):
        path = self.binary / "it10_12_7.bin"
        path.write_bytes(b"bad format")
        with self.assertRaisesRegex(ValueError, "CANSINL2"):
            self.convert(dry_run=True)
        path = self.pack(10, 12)
        with path.open("r+b") as stream:
            stream.truncate(path.stat().st_size - 4)
        with self.assertRaisesRegex(ValueError, "tronqué"):
            self.convert(dry_run=True)

    def test_gaps_overlap_and_bounds(self):
        (self.binary / "it13_16_7.bin").unlink()
        self.pack(14, 16)
        with self.assertRaisesRegex(ValueError, "manquantes"):
            self.convert()
        self.pack(12, 14)
        with self.assertRaisesRegex(ValueError, "chevauchement"):
            self.convert()
        with self.assertRaisesRegex(ValueError, "au moins deux"):
            self.convert(first=11, last=11)

    def test_plane_selection(self):
        self.pack(10, 16, ix0=8)
        with self.assertRaisesRegex(ValueError, "plusieurs plans"):
            self.convert()
        self.convert(ix0=7, dry_run=True)


if __name__ == "__main__":
    unittest.main()
