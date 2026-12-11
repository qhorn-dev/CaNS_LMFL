#!/usr/bin/env python3
"""Check physical plan selection, MPI ownership and partial blocks on restart."""
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile

import numpy as np

SRC = Path(__file__).resolve().parents[1]
EXE = Path(os.environ["CANS_TEST_EXE"]).resolve()
ENV = dict(os.environ, OMP_NUM_THREADS="1", OMPI_MCA_rmaps_base_oversubscribe="1")
GRID = (16, 12, 8)
PLANES = {3, 5, 13}
BASE = (SRC / "input.nml").read_text()
BASE = BASE.replace("ng = 64, 48, 32", "ng = 16, 12, 8").replace("nstep = 20,", "nstep = 6,")
BASE = BASE.replace("dt_f = -1.", "dt_f = 0.002").replace("isave = 10", "isave = 1")
BASE = BASE.replace("dims = 0, 0", "dims = 2, 2")
BASE = BASE.replace("is_inlet_record = F\n", "is_inlet_record = T\n", 1)
BASE = BASE.replace("x0 = 2., 4., 6.", "x0 = 1.47, 2.5, 6.6", 1).replace("save_freq = 10", "save_freq = 3", 1)


def run(case, deck, checkpoint=None, error=None):
    data = case / "data"
    data.mkdir(parents=True)
    (case / "input.nml").write_text(deck)
    if checkpoint:
        shutil.copyfile(checkpoint, data / "fld.bin")
    result = subprocess.run(
        ["mpiexec", "-n", "4", str(EXE)], cwd=case, env=ENV,
        capture_output=True, text=True, timeout=30,
    )
    log = result.stdout + result.stderr
    if error:
        assert result.returncode and error in log, log
    else:
        assert result.returncode == 0 and "*** Fim ***" in log, log


def expected_fields(case, step, ix):
    path = case / "data" / f"fld_{step:07d}.bin"
    u, v, w, p = np.frombuffer(path.read_bytes()[:-16], dtype="=f8").reshape(4, *GRID[::-1])
    return np.stack((u[..., ix-1], u[..., ix-2], v[..., ix-1], w[..., ix-1], p[..., ix-1])).transpose(0, 2, 1)


def check_planes(case, blocks, indices=PLANES):
    names = {f"it{first}_{last}_{ix}.bin" for first, last in blocks for ix in indices}
    assert {p.name for p in case.glob("it*.bin")} == names
    for first, last in blocks:
        nrec = last-first+1
        for ix in indices:
            raw = (case / f"it{first}_{last}_{ix}.bin").read_bytes()
            assert raw[:8] == b"CANSINL2"
            assert struct.unpack("=6i", raw[8:32]) == (12, 8, nrec, ix, first, last)
            fields = np.frombuffer(raw[32:], dtype="=f4").reshape(5, 12, nrec, 8)
            for t, step in enumerate(range(first, last+1)):
                np.testing.assert_array_equal(fields[:, :, t, :], expected_fields(case, step, ix).astype("f4"))


with tempfile.TemporaryDirectory(prefix="cans-multi-record-") as tmp:
    root = Path(tmp)
    for axis in (1, 2, 3):
        case = root / f"pencil-{axis}"
        deck = BASE.replace("ipencil_axis = 1", f"ipencil_axis = {axis}")
        run(case, deck)
        check_planes(case, [(1, 3), (4, 6)])
    case = root / "restart"
    run(case, BASE.replace("ipencil_axis = 1", "ipencil_axis = 2").replace("restart = F", "restart = T"),
        checkpoint=root / "pencil-2/data/fld_0000002.bin")
    check_planes(case, [(3, 3), (4, 6)])
    legacy = root / "legacy"
    run(legacy, BASE.replace("&save_plans", "&save_inlet").replace("x0 = 1.47, 2.5, 6.6", "ix0 = 3"))
    check_planes(legacy, [(1, 3), (4, 6)], {3})
    run(root / "duplicate", BASE.replace("x0 = 1.47, 2.5, 6.6", "x0 = 1.47, 1.51"),
        error="two x0 positions select the same grid plane")
    run(root / "outside", BASE.replace("x0 = 1.47, 2.5, 6.6", "x0 = 9."),
        error="x0 must lie in")
print("PASS multi-plane payloads on X/Y/Z pencils, partial restart, legacy namelist and invalid positions")
