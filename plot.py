import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

nX = 1000
nY = 1000

files = glob.glob('./data/u_*.bin')
files.sort(key=lambda x: int(os.path.basename(x).split('_')[1].split('.')[0]))

try:
    surface_data = np.loadtxt('DomainSurface.dat')
    times = surface_data[:, 0]
    surfaces = surface_data[:, 1]
except OSError:
    times = np.array([])
    surfaces = np.array([])

plt.style.use('dark_background')
fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(2, 2, width_ratios=[1.2, 1])

ax1 = fig.add_subplot(gs[:, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[1, 1])

im = ax1.imshow(np.zeros((nY, nX)), cmap='RdBu_r', extent=[0, 1, 0, 1], origin='lower', vmin=-0.15, vmax=0.15)
fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)
line, = ax3.plot([], [], color='red')

ax1.set_title('Higgs Field Evolution (u)')
ax2.set_title('Field Value Distribution (Symmetry Breaking)')
ax3.set_title('Total Domain Wall Surface S(t)')

ax3.grid(True, linestyle='--', alpha=0.3)
fig.tight_layout()

def update(frame_idx):
    data = np.fromfile(files[frame_idx], dtype=np.float64).reshape((nY, nX))
    im.set_array(data)
    
    ax2.clear()
    ax2.hist(data.flatten(), bins=50, range=(-1.5, 1.5), color='lightseagreen')
    ax2.set_title('Field Value Distribution (Symmetry Breaking)')
    ax2.set_xlim(-1.5, 1.5)
    ax2.set_ylim(0, 120000)
    
    current_idx = min(frame_idx, len(times) - 1)
    if current_idx >= 0:
        line.set_data(times[:current_idx+1], surfaces[:current_idx+1])
        
    ax3.set_xlim(0, max(5.0, times[-1]) if len(times) > 0 else 5.0)
    ax3.set_ylim(0, max(0.0175, np.max(surfaces) * 1.1) if len(surfaces) > 0 else 0.0175)
        
    return im, line

ani = animation.FuncAnimation(fig, update, frames=len(files), blit=False)
ani.save('simulation_diagnostic.gif', writer='pillow', fps=15)
