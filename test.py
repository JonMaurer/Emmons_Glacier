import numpy as np
import firedrake

with firedrake.CheckpointFile("initial-state.h5", "r") as chk:
    mesh = chk.load_mesh(name="emmons")
    b = chk.load_function(mesh, name="bed")
    h = chk.load_function(mesh, name="thickness")

assert not np.any(np.isnan(h.dat.data_ro))
