# Emmons Steady State
import geojson
import rasterio
import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
import firedrake
from firedrake import (
    Constant, inner, jump, grad, dx, avg, dS,
    min_value, conditional, pi
)
import icepack
import irksome
from matplotlib.ticker import AutoMinorLocator
import matplotlib.colors as col
from tqdm.notebook import trange, tqdm

# Read in initialization checkpt
checkpt_fn = "initial-state.h5"
with firedrake.CheckpointFile(checkpt_fn, "r") as chk:
    mesh = chk.load_mesh()
    h_read = chk.load_function(mesh, name="thickness")
    b_read = chk.load_function(mesh, name="bed")

# Function Spaces
dg0 = firedrake.FiniteElement("DG", "triangle", 0)
dg1 = firedrake.FiniteElement("DG", "triangle", 1)
cg1 = firedrake.FiniteElement("CG", "triangle", 1)

V = firedrake.VectorFunctionSpace(mesh, cg1)
Q = firedrake.FunctionSpace(mesh, dg1)

s_read = icepack.interpolate(h_read + b_read, Q)

# Initial Solves
from icepack2.constants import gravity, ice_density, glen_flow_law
A = icepack.rate_factor(Constant(279.15)) 

print(f'Enhancement Factor: {icepack.rate_factor(279.15) / icepack.rate_factor(273.15)}') # enhancement factor

h0 = h_read.copy(deepcopy = True)
s0 = s_read.copy(deepcopy = True)

from icepack2.constants import gravity as g, ice_density as ρ_I, glen_flow_law, water_density as ρ_W

# Method for DG0 surface
ρ = Constant(ρ_I)
g = Constant(g)
ρ_W = Constant(ρ_W)

τ_d = firedrake.Function(V)
σ = firedrake.TestFunction(V)
ν = firedrake.FacetNormal(mesh)

F_cells = (inner(τ_d, σ) + ρ*g*h0 * inner(grad(s0), σ)) * dx
F_facets = -inner(avg(ρ*g*h0) * jump(s0, ν), avg(σ)) * dS
F = F_cells + F_facets

firedrake.solve(F == 0, τ_d)

n = Constant(glen_flow_law)

u_sia = firedrake.Function(V)
v = firedrake.TestFunction(V)

u_shear = (-2/(n+2)) * h0 * A * (inner(τ_d, τ_d) ** 0.5) ** (n-1) * τ_d
F = inner(u_sia - u_shear, v) * dx

solver_params = {"snes_type": "ksponly", "ksp_type": "gmres"}
fc_params = {"quadrature_degree": 6}
params = {"solver_parameters": solver_params, "form_compiler_parameters": fc_params}
firedrake.solve(F == 0, u_sia, **params)

u = firedrake.Function(V)

Σ = firedrake.TensorFunctionSpace(mesh, dg0, symmetry=True)
T = firedrake.VectorFunctionSpace(mesh, cg1)
Z = V * Σ * T
z = firedrake.Function(Z)

z.sub(0).assign(u);

h = h0.copy(deepcopy = True)
s = s0.copy(deepcopy = True)
b = b_read.copy(deepcopy = True)

τ_c = Constant(0.1) # Critical Stress (set to 0.1 mPa)
ε_c = Constant(A * τ_c ** n) # multiply by very small Λ for SIA-like

K = h * A / (n + 2)

t = Constant(0.0)
U_0 = Constant(20.0)
ΔU = Constant(15.0)

U_c = U_0 + ΔU * firedrake.sin(2 * pi * t)# + ϕ) # Critical velocity -> 0 completely turns of long. stress (SIA-like) 100
#U_c = Constant(8.0) 
u_c = K * τ_c ** n + U_c

glen_rheology = {
    "flow_law_exponent": n,
    "flow_law_coefficient": ε_c / τ_c ** n,
    "sliding_exponent": n,
    "sliding_coefficient": u_c / τ_c ** n,
}

α = firedrake.Constant(1e-4)
linear_rheology = {
    "flow_law_exponent": 1,
    "flow_law_coefficient": ε_c / τ_c,
    "sliding_exponent": 1,
    "sliding_coefficient": u_c / τ_c,
}

u, M, τ = firedrake.split(z)
fields = {
    "velocity": u,
    "membrane_stress": M,
    "basal_stress": τ,
    "thickness": h,
    "surface": s,
}

v, N, σ = firedrake.TestFunctions(Z)

degree = 1
qdegree = max(8, degree ** glen_flow_law)
inflow_ids = [1]
#side_wall_ids = [1, 3]
bc = firedrake.DirichletBC(Z.sub(0), Constant((2.0, 8.0)), inflow_ids)# -----> Inflow set to some velocity 5.0, 11.0
pparams = {
    "bcs": bc,
    "form_compiler_parameters": {"quadrature_degree": qdegree},
}

sparams = {
    "solver_parameters": {
        "snes_monitor": None,
        #"snes_linesearch_monitor": None,
        "snes_type": "newtonls",
        "snes_max_it": 200,
        "snes_divergence_tolerance": 1e250,
        "snes_linesearch_type": "secant",
        "snes_linesearch_max_it": 5,
        "ksp_type": "gmres",
        "pc_type": "lu",
        "pc_factor_mat_solver_type": "mumps",
    },
}

from icepack2 import model
from icepack2.model.variational import momentum_balance, flow_law, friction_law

H = Constant(100.0)

F = (
    momentum_balance(**fields, test_function=v)
    + firedrake.replace(flow_law(**fields, **glen_rheology, test_function=N), {h: H})
    + α * firedrake.replace(flow_law(**fields, **linear_rheology, test_function=N), {h: H})
    + friction_law(**fields, **glen_rheology, test_function=σ)
    + α * friction_law(**fields, **linear_rheology, test_function=σ)
)

momentum_problem = firedrake.NonlinearVariationalProblem(F, z, **pparams)
momentum_solver = firedrake.NonlinearVariationalSolver(momentum_problem, **sparams)

num_continuation_steps = 10
for exponent in np.linspace(1.0, 3.0, num_continuation_steps):
    n.assign(exponent)
    momentum_solver.solve()

u_init, M_init, τ_init = z.subfunctions

# SMB Field
s_min = s.dat.data_ro.min()
s_max = s.dat.data_ro.max()
s_diff = int(np.round(s_max - s_min))

s_vals = np.linspace(s_min, s_max, s_diff)
a_vals = np.zeros(s_diff)

a_max = 10
ela = 2700

z = [s_min, ela, s_max] #[s0, ela OR wind_elev, smax]
b_dot = [-10, 4, a_max] # [b_t, b_max, a_max OR wind scour]

windS_elev = z[1]

# Slope calculations
m1 = (b_dot[1] - b_dot[0]) / (z[1] - z[0])         # Normal da/dz
y1_int = b_dot[1] - m1 * z[1]

m2 = (b_dot[2] - b_dot[1]) / (z[2] - z[1])         # Wind scour da/dz
y2_int = b_dot[2] - m2 * z[2]

expr2 = conditional(                               # Below wind scour
    windS_elev >= s,
    (m1 * s) + y1_int,
    0,
)

expr = conditional(                                # Above wind scour
    windS_elev < s,                                 #condition
    min_value(a_max, y2_int + (m2 * s)),
    expr2,                                          # false val
)

# Wrapping it into a function 
def smb2(s):
    return expr

a = firedrake.Function(Q).interpolate(smb2(s))
a.dat.data_ro.sum()

# Run Params
W = V * Σ * T * Q

w = firedrake.Function(W)

w.sub(0).assign(u_init)
w.sub(1).assign(M_init)
w.sub(2).assign(τ_init)
w.sub(3).project(h);

u, M, τ, h = firedrake.split(w)
v, N, σ, η = firedrake.TestFunctions(W)

Γ = 1e-4

fields = {
    "velocity": u,
    "membrane_stress": M,
    "basal_stress": τ,
    "thickness": h,
    "surface": b + h,
}

F_momentum = (
    momentum_balance(**fields, test_function=v)
    + firedrake.replace(flow_law(**fields, **glen_rheology, test_function=N), {h: H})
    + α * firedrake.replace(flow_law(**fields, **linear_rheology, test_function=N), {h: H})
    + friction_law(**fields, **glen_rheology, test_function=σ)
    + α * friction_law(**fields, **linear_rheology, test_function=σ)
)

F_mass = model.mass_balance(thickness=h, velocity=u, accumulation=a, test_function=η)

F = F_momentum + F_mass

tableau = irksome.BackwardEuler()
dt = Constant(1.0/365.25)

lower = firedrake.Function(W)
upper = firedrake.Function(W)
lower.assign(-np.inf)
upper.assign(+np.inf)
lower.subfunctions[3].assign(0.0)
bounds = ("stage", lower, upper)

vparams = {
    "snes_monitor": None, #":emmons-output-vi.log",
    "snes_linesearch_monitor": None,
    "snes_type": "vinewtonrsls",
    "snes_max_it": 200,
    "snes_divergence_tolerance": 1e250,
    "snes_linesearch_type": "secant", # or "nleqerr" OR "bt"
    #"snes_linesearch_order": 1,
    "snes_linesearch_max_it": 60,
    "ksp_type": "gmres",
    "pc_type": "lu",
    "pc_factor_mat_solver_type": "mumps",
}

bc = firedrake.DirichletBC(W.sub(0), Constant((0, 0)), inflow_ids)# + side_wall_ids)

bparams = {
    "solver_parameters": vparams,
    "form_compiler_parameters": fc_params,
    "stage_type": "value",
    "basis_type": "Bernstein",
    "bounds": bounds,
}

solver = irksome.TimeStepper(F, tableau, t, dt, w, **bparams)

# Growth Run w/ no debris
us = [w.subfunctions[0].copy(deepcopy=True)]
hs = [w.subfunctions[3].copy(deepcopy=True)]
a_s = []
Uc_list = []

dt.assign(1.0/12)
final_time = 1000.0
num_steps = int(final_time / float(dt))
timesteps = np.linspace(0, final_time, num_steps + 1)
#with firedrake.CheckpointFile('emmons-SteadySMBElev_highRes.h5', "w") as chk:
with firedrake.CheckpointFile('emmons-steady-state.h5', "w") as chk:
    chk.save_function(w, name="mono", idx=0)
    for step in trange(num_steps):
        
        s.interpolate(b + h) 
    
        solver.advance()
        h = w.subfunctions[3]
        a.interpolate(smb2(b + h))
        t.assign(t + dt)
        
        us.append(w.subfunctions[0].copy(deepcopy=True))
        hs.append(w.subfunctions[3].copy(deepcopy=True))
        a_s.append(a.copy(deepcopy=True))
        Uc_list.append(float(U_c))

        chk.save_function(w, name="mono", idx=step + 1)
                                                                                                      
    chk.save_function(b, name = "bed", idx=step + 1)    
    chk.h5pyfile.create_dataset("timestep", data=timesteps)
