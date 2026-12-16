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
import matplotlib as mpl

# Publication style
mpl.rcParams.update({
    # Font
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'DejaVu Serif'],
    'font.size': 11,

    # Axes
    'axes.labelsize': 12,
    'axes.titlesize': 12,
    'axes.titleweight': 'bold',
    'axes.linewidth': 1.0,

    # Ticks
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'xtick.direction': 'in',
    'ytick.direction': 'in',
    'xtick.major.size': 4,
    'ytick.major.size': 4,
    'xtick.minor.size': 2,
    'ytick.minor.size': 2,

    # Lines
    'lines.linewidth': 1.8,

    # Legend
    'legend.fontsize': 10,
    'legend.frameon': False,

    # Figure
    'figure.figsize': (6.5, 4),
    'figure.dpi': 150,

    # Export
    'savefig.dpi': 600,
    'savefig.format': 'pdf',

    # Math text
    'mathtext.fontset': 'stix',
})

# Checkpoint load
with firedrake.CheckpointFile('emmons-SteadyLoRes.h5', "r") as chk:
    mesh = chk.load_mesh()
    timesteps = np.array(chk.h5pyfile["timesteps"])
    b = chk.load_function(mesh, name="bed", idx=len(timesteps) - 1)
    
    w = chk.load_function(mesh, name="mono", idx = 0)
    u, M, τ, h = firedrake.split(w)
    hs = [
        chk.load_function(mesh, name="thickness", idx=idx)
        for idx in range(len(timesteps))
    ]
    us = [
        chk.load_function(mesh, name="velocity", idx=idx)
        for idx in range(len(timesteps))
    ]


# Remake Function Spaces
dg1 = firedrake.FiniteElement("DG", "triangle", 1)
cg1 = firedrake.FiniteElement("CG", "triangle", 1)

Q = firedrake.FunctionSpace(mesh, dg1) 
V = firedrake.VectorFunctionSpace(mesh, cg1)

# Generate Some Fields We Need for Plotting
s_0 = h + b
s = icepack.interpolate(s_0, Q)

volumes = np.array([firedrake.assemble(h*dx) / 1e9 for h in hs])

# Park Data Comparison 
## Data source MORA 23 table 14

park_date = [1896, 1913, 1971, 1994, 2009, 2015, 2021] # year
park_vol = [1.246, 0.798, 0.673, 0.679, 0.665, 0.662, 0.657] # km^3
vol_errors = [0.436, 0.279, 0.236, 0.237, 0.230, 0.232, 0.230]

fig, ax = plt.subplots(1, 2, figsize = (12, 6), sharey = True)
color = 'tab:blue'
ax[0].set_title('Model Output', fontweight = 'bold')
ax[0].set_xlabel('Time (dt)', fontweight = 'bold')
ax[0].set_ylabel("Ice Volume ($km^3$)", fontweight = 'bold')
ax[0].plot(volumes, color=color)
ax[0].tick_params(axis='y')

ax[0].xaxis.set_minor_locator(AutoMinorLocator())
ax[0].tick_params(which='both')
ax[0].tick_params(which='major')
ax[0].tick_params(which='minor')
ax[0].yaxis.set_minor_locator(AutoMinorLocator())

ax[0].grid()
ax[0].grid(which='minor', linestyle=':', linewidth='0.5', color='gray')

color = 'tab:red'
ax[1].set_title('Park Observations (Not Cts)', fontweight = 'bold')
ax[1].set_xlabel('Time (Years)', fontweight = 'bold')
ax[1].axvline(x = 1963, color = 'k', label = 'Rock Fall')
ax[1].plot(park_date, park_vol, color=color, linestyle ='dashed')
ax[1].scatter(park_date, park_vol, color=color)
ax[1].errorbar(park_date, park_vol,
               yerr = vol_errors,
               capsize=3,       
               capthick=1.2,
               linestyle ='dashed',
               color = color)
ax[1].tick_params(axis='y', labelcolor=color)
ax[1].legend()

ax[1].xaxis.set_minor_locator(AutoMinorLocator())
ax[1].tick_params(which='both')
ax[1].tick_params(which='major')
ax[1].tick_params(which='minor')
ax[1].yaxis.set_minor_locator(AutoMinorLocator())

ax[1].grid()
ax[1].grid(which='minor', linestyle=':', linewidth='0.5', color='gray')

fig.tight_layout()

fig.savefig(
    'emmons_postSS.png',
    dpi=600,
    bbox_inches='tight',
    pad_inches=0.05,
    facecolor='white',
    transparent=False
)

## XY Plot w/ Sat Background
fp = 'LC08_L1TP_045027_20250713_20250726_02_T1_B8_TOA.tif'

bed_file = rasterio.open(fp, 'r')

transform = bed_file.transform
window = rasterio.windows.from_bounds(
    left=xmin, bottom=ymin, right=xmax, top=ymax, transform=transform
).round_lengths().round_offsets()

b_obs = bed_file.read(indexes=1, window=window, masked = True)

left=594790.788972
bottom=5188892.145092 
right=601987.779641 
top=5195038.951454

import matplotlib.image as mpimg

norm = col.Normalize(vmin=0., vmax=250)
alpha = 0.85

fig, axes = plt.subplots(2, 2, figsize = (12,12), 
                         sharex = True, sharey = True
                        )
# P1
axes[0, 0].set_title('Simulated 1896 Thickness [m]', fontweight = 'bold')
axes[0, 0].set_aspect("equal")
axes[0, 0].imshow(
    b_obs,
    extent=[left, right, bottom, top],
    cmap="Greys_r",
    origin='upper',
    alpha= alpha,
    zorder=0
)

thick = firedrake.tripcolor(h_read,
                             cmap = 'Blues',
                             vmin = 0,
                             vmax = 160,
                             shading="gouraud",
                             alpha =0.8,
                             axes=axes[0, 0])
scalebar = ScaleBar(1, 
                    "m", 
                    length_fraction=0.5,
                    location = 'lower right'
                   )
axes[0, 0].add_artist(scalebar)

axes[0, 0].set_xticks([])
axes[0, 0].set_yticks([])

fig.colorbar(thick, 
             orientation = 'vertical', 
             shrink=0.6, 
             pad = 0.03, 
             aspect=50,
            )

#P2
axes[0, 1].set_title('Simulated Modern Thickness [m]', fontweight = 'bold')
axes[0, 1].set_aspect("equal")
axes[0, 1].imshow(
    b_obs,
    extent=[left, right, bottom, top],
    origin='upper',
    cmap="Greys_r",
    alpha= alpha,
    zorder=0
)
thick1 = firedrake.tripcolor(hs[-1], 
                             num_sample_points=1, 
                             cmap = 'Blues',
                             vmin = 0,
                             vmax = 160,
                             shading="gouraud", 
                             alpha =0.8,
                             axes=axes[0, 1])
scalebar1 = ScaleBar(1, 
                    "m", 
                    length_fraction=0.5,
                    location = 'lower right'
                   )
axes[0, 1].add_artist(scalebar1)

axes[0, 1].set_xticks([])
axes[0, 1].set_yticks([])
fig.colorbar(thick1, 
             shrink=0.6, 
             pad = 0.03, 
             aspect=50,
            )

#P3
axes[1, 0].set_title('1896 Velocity [m/yr]', fontweight = 'bold')
axes[1, 0].set_aspect("equal")
axes[1, 0].imshow(
    b_obs,
    extent=[left, right, bottom, top],
    origin='upper',
    cmap="Greys_r", 
    alpha= alpha,
    zorder=0
)
vel = firedrake.quiver(us[1],  
                             norm = norm, 
                             cmap = 'plasma', 
                             edgecolor='black',
                             axes=axes[1, 0])
scalebar2 = ScaleBar(1, 
                    "m", 
                    length_fraction=0.5,
                    location = 'lower right'
                   )
axes[1, 0].add_artist(scalebar2)

axes[1, 0].set_xticks([])
axes[1, 0].set_yticks([])
fig.colorbar(vel, 
             orientation = 'vertical', 
             shrink=0.6, 
             pad = 0.03, 
             aspect=50,
            )

#P4
axes[1, 1].set_title('Modern Velocity [m/yr]', fontweight = 'bold')
axes[1, 1].set_aspect("equal")
axes[1, 1].imshow(
    b_obs,
    extent=[left, right, bottom, top],
    cmap="Greys_r",
    origin='upper',
    alpha= alpha,
    zorder=0
)
vel1 = firedrake.quiver(us[-7],
                              norm = norm,
                              cmap = 'plasma', 
                              edgecolor='black',
                              axes=axes[1, 1])
scalebar3 = ScaleBar(1, 
                    "m", 
                    length_fraction=0.5,
                    location = 'lower right'
                   )
axes[1, 1].add_artist(scalebar3)

axes[1, 1].set_xticks([])
axes[1, 1].set_yticks([])
fig.colorbar(vel1, 
             orientation = 'vertical', 
             shrink=0.6, 
             pad = 0.03, 
             aspect=50,
            )

plt.subplots_adjust(wspace = 0.01,
                    hspace=0.01)
plt.tight_layout()

fig.savefig(
    'emmons_SS_XYs.png',
    dpi=600,
    bbox_inches='tight',
    pad_inches=0.05,
    facecolor='white',
    transparent=False
)

# Szn min/max velocity plot
kw = {
    "boundary_kw": {"colors": ["k", "k", "k", "k"],"linewidth": 0.75},
    "interior_kw": {"linewidth": 0.01},
}

fig = plt.figure(constrained_layout=True)

axs = fig.subplot_mosaic([['Left', 'TopRight'],['Left', 'BottomRight']],
                          gridspec_kw={'width_ratios':[2, 1]})

axs['Left'].set_title('Average Velocity', fontweight="bold")
firedrake.triplot(mesh, axes=axs['Left'], **kw);
colors = firedrake.quiver(us[-7],
                          norm = norm, 
                          cmap = 'plasma',
                          axes=axs['Left'])
axs['Left'].set_xticks([])
axs['Left'].set_yticks([])
axs['Left'].grid()
axs['Left'].grid(which='minor', linestyle=':', linewidth='0.5', color='gray')
scalebar = ScaleBar(1, 
                    "m", 
                    length_fraction=0.5,
                    location = 'lower right'
                   )
axs['Left'].add_artist(scalebar)

axs['BottomRight'].set_title('Winter Velocity', fontweight="bold")
firedrake.triplot(mesh, axes=axs['BottomRight'], **kw);
colors = firedrake.quiver(us[-4],
                              norm = norm,
                              cmap = 'plasma',
                              axes=axs['BottomRight'])
axs['TopRight'].set_xticks([])
axs['TopRight'].set_yticks([])

axs['TopRight'].set_title('Summer Velocity', fontweight="bold")
firedrake.triplot(mesh, axes=axs['TopRight'], **kw);
colors = firedrake.quiver(us[-10],
                          norm = norm,
                          cmap = 'plasma',
                          axes=axs['TopRight'])
axs['BottomRight'].set_xticks([])
axs['BottomRight'].set_yticks([])

fig.colorbar(colors, ax=[axs['Left'], axs['TopRight'], axs['BottomRight']],
             orientation = 'vertical', 
             #shrink=0.9, 
             pad = 0.03, 
             aspect=50,
             #label = '(m/yr)'
            )
fig.savefig(
    'emmons_szn_velo.png',
    dpi=600,
    bbox_inches='tight',
    pad_inches=0.05,
    facecolor='white',
    transparent=False
)



