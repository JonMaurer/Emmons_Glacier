import numpy as np
import geojson
import rasterio
import rioxarray
import firedrake
import icepack


# Read in the outline, then make a mesh and function space
outline_filename = "outlines/emmons_1896.geojson"
with open(outline_filename, "r") as outline_file:
    outline = geojson.load(outline_file)

gmsh_mesh = icepack.meshing.collection_to_gmsh(outline)
gmsh_mesh.write("emmons.msh")
mesh = firedrake.Mesh("emmons.msh", name="emmons")

cg1 = firedrake.FiniteElement("CG", "triangle", 1)
S = firedrake.FunctionSpace(mesh, cg1)

# Read the bed and thickness data; pad the thickness data with zeros
bed_filename = "data/basalsurf-32610.tif"
with rasterio.open(bed_filename, "r") as bed_data:
    b = icepack.interpolate(bed_data, S)

thickness_filename = "data/model-2/RGI60-02/thickness_RGI60-02.14297.tif"
xs, ys = mesh.coordinates.dat.data_ro.T
thickness_data = (
    rioxarray.open_rasterio(thickness_filename)
    .squeeze("band", drop=True)
    .rio.pad_box(xs.min(), ys.min(), xs.max(), ys.max(), constant_values=0)
)
h = icepack.interpolate(thickness_data, S)
h.dat.data[:] = np.nan_to_num(h.dat.data_ro, nan=0.0)

# Save the results to disk
with firedrake.CheckpointFile("initial-state.h5", "w") as chk:
    chk.save_mesh(mesh)
    chk.save_function(b, name="bed")
    chk.save_function(h, name="thickness")
