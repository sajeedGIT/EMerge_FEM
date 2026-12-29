"""WR-90 X-band (designed around 9-11 GHz) Faraday-rotation isolator: ferrite rod + 45 deg twisted waveguide.

Chain (along +z):
  port 1 WR-15 -> step -> circular guide with resistive vane -> ferrite rod
  (+45 deg Faraday rotation) -> step -> twisted WG (back to 0 deg) -> port 2
Forward: +45 (ferrite) - 45 (twist) = 0 deg, passes.
Reverse: +45 (twist) + 45 (ferrite) = 90 deg, absorbed by the vane.
"""
import sys, json
import numpy as np
import emerge as em

# ---------- Ferrite fix for EMerge 3.0.10 ----------
from emr import curlcurl
import emerge._emerge.physics.microwave.assembly.emr_microwave as emm
from emerge._emerge.physics.microwave.simjob import SimJob
from emerge._emerge.solvers import MatrixType

class _Kernel:
    LOWER = True   # which local triangle is taken from the transposed run
    def __getattr__(self, name):
        return getattr(curlcurl, name)
    def _matrix_builder(self, *args):
        args = list(args)
        ur = args[7]
        dE, dB, rows, cols = curlcurl._matrix_builder(*args)
        if np.allclose(ur, ur.transpose(1, 0, 2)):
            return dE, dB, rows, cols
        args[7] = np.ascontiguousarray(ur.transpose(1, 0, 2))
        dE_t = curlcurl._matrix_builder(*args)[0]
        n = 20                                   # DoF per second-order tetrahedron
        k = np.arange(dE.size) % (n*n)
        i, j = k//n, k % n
        swap = (i > j) if self.LOWER else (i < j)
        return np.where(swap, dE_t, dE), dB, rows, cols

emm.curlcurl = _Kernel()

_init = SimJob.__init__
def _unsym(self, *a, **k):
    _init(self, *a, **k)
    self.mtype = MatrixType.UNSYMMETRIC          # use the general (LU) solver
SimJob.__init__ = _unsym

mm = 1e-3
P = dict(a=22.86, b=10.16,      # WR-90 aperture
         r=10.8,                # circular guide radius
         r_f=2.38,                # ferrite rod radius
         L_f=21.27,               # ferrite rod length
         L_tip=4.53,              # PTFE sleeve length at each rod end
         step_b=16.58, L_step=12.03,# transition section
         L_card=32.41, L_card2=15, Rs=86.97, t_card=0.6,
         tw_deg=45.0, N_tw=5, L_tw=45.0,
         Ms_G=1800.0, H0_Oe=300.0, alpha=0.01, er_f=14.0,
         B_sign=1,
         f1=9.5, f2=10.5, nf=11, res=0.33, show=1,
         part='full')            # 'full', 'rotator', 'transition' or 'twist'
if len(sys.argv) > 1:
    P.update(json.loads(sys.argv[1]))

# ---------- Polder permeability tensor, bias along z ----------
GAMMA = 2.8e6  # Hz per Oe
def mu_tensor(f):
    w, wm = 2*np.pi*f, 2*np.pi*GAMMA*P['Ms_G']
    w0 = 2*np.pi*GAMMA*P['H0_Oe'] + 1j*P['alpha']*w
    mu = 1 + w0*wm/(w0**2 - w**2)
    kap = P['B_sign']*w*wm/(w0**2 - w**2)
    return np.array([[mu, 1j*kap, 0], [-1j*kap, mu, 0], [0, 0, 1]], dtype=complex)

ferrite = em.Material(er=P['er_f'], tand=P.get('tand_f', 5e-4), ur=em.FreqDependent(matrix=mu_tensor),
                      color="#444444", name="Ferrite")
ptfe = em.Material(er=2.1, tand=3e-4, color="#eeeeee", name="PTFE")
vane_mat = em.Material(er=1.0, cond=1.0/(P['Rs']*P['t_card']*mm), color="#aa3300", name="Vane")

model = em.Simulation('faraday_isolator_wr90')
a, b, r = P['a']*mm, P['b']*mm, P['r']*mm

def box(w, h, L, z, angle=0.0):
    v = em.geo.Box(w, h, L, position=(-w/2, -h/2, z))
    if angle:
        v = em.geo.rotate(v, (0, 0, 0), (0, 0, 1), angle)
    return v

def cyl(radius, L, z):
    return em.geo.Cylinder(radius, L, cs=em.CoordinateSystem(
        em.XAX, em.YAX, em.ZAX, np.array([0, 0, z])), Nsections=12)

if P['part'] == 'full':
    z = 0.0
    port1_box = box(a, b, 8*mm, z);                      z += 8*mm
    step1 = box(a, P['step_b']*mm, P['L_step']*mm, z);   z += P['L_step']*mm

    L_circ = (P['L_card'] + P['L_f'] + 2*P['L_tip'] + P['L_card2'] + 8.0)*mm
    z_c = z
    circ = cyl(r, L_circ, z_c)
    vane = box(1.9*r, P['t_card']*mm, P['L_card']*mm, z_c + 2*mm)
    z_f = z_c + (P['L_card'] + 4.0)*mm
    # second vane at the output end absorbs what the twisted guide cannot accept
    vane2 = box(1.9*r, P['t_card']*mm, P['L_card2']*mm,
                z_c + L_circ - (P['L_card2'] + 1.0)*mm, P['tw_deg'])
    tip1 = cyl(P['r_f']*mm, P['L_tip']*mm, z_f)
    rod = cyl(P['r_f']*mm, P['L_f']*mm, z_f + P['L_tip']*mm)
    tip2 = cyl(P['r_f']*mm, P['L_tip']*mm, z_f + (P['L_tip'] + P['L_f'])*mm)
    z += L_circ

    step2 = box(a, P['step_b']*mm, P['L_step']*mm, z, P['tw_deg']);  z += P['L_step']*mm
    twist, dz = [], P['L_tw']*mm/P['N_tw']
    for i in range(P['N_tw']):
        ang = P['tw_deg']*(1 - (i + 0.5)/P['N_tw'])
        twist.append(box(a, b, dz, z, ang)); z += dz
    port2_box = box(a, b, 8*mm, z)

    for vol in [port1_box, step1, circ, step2, port2_box] + twist:
        vol.set_material(em.lib.AIR)
    rod.set_material(ferrite); tip1.set_material(ptfe); tip2.set_material(ptfe)
    vane.set_material(vane_mat); vane2.set_material(vane_mat)
    for v in (rod, tip1, tip2, vane, vane2):
        v.prio_up()

else:
    z = 0.0
    port1_box = box(a, b, 8*mm, z); z += 8*mm
    if P['part'] == 'transition':      # rect -> step -> circle -> step -> rect
        parts = [box(a, P['step_b']*mm, P['L_step']*mm, z)]; z += P['L_step']*mm
        parts.append(cyl(r, 30*mm, z)); z += 30*mm
        parts.append(box(a, P['step_b']*mm, P['L_step']*mm, z)); z += P['L_step']*mm
        end = 0.0
    elif P['part'] == 'rotator':       # ferrite section, output port turned 45 deg
        parts = [box(a, P['step_b']*mm, P['L_step']*mm, z)]; z += P['L_step']*mm
        Lc = (P['L_f'] + 2*P['L_tip'] + 12.0)*mm
        parts.append(cyl(r, Lc, z))
        tip1 = cyl(P['r_f']*mm, P['L_tip']*mm, z + 6*mm)
        rod = cyl(P['r_f']*mm, P['L_f']*mm, z + (6 + P['L_tip'])*mm)
        tip2 = cyl(P['r_f']*mm, P['L_tip']*mm, z + (6 + P['L_tip'] + P['L_f'])*mm)
        rod.set_material(ferrite); tip1.set_material(ptfe); tip2.set_material(ptfe)
        for v in (rod, tip1, tip2):
            v.prio_up()
        z += Lc
        parts.append(box(a, P['step_b']*mm, P['L_step']*mm, z, P['tw_deg'])); z += P['L_step']*mm
        end = P['tw_deg']
    else:                              # twisted guide alone
        parts, dz = [], P['L_tw']*mm/P['N_tw']
        for i in range(P['N_tw']):
            parts.append(box(a, b, dz, z, P['tw_deg']*(i + 0.5)/P['N_tw'])); z += dz
        end = P['tw_deg']
    port2_box = box(a, b, 8*mm, z, end)
    for vol in [port1_box, port2_box] + parts:
        vol.set_material(em.lib.AIR)

model.commit_geometry()
model.mw.set_frequency_range(P['f1']*1e9, P['f2']*1e9, P['nf'])
model.mw.set_resolution(P['res'])
model.generate_mesh()
if P['show']:
    model.view()

model.mw.bc.RectangularWaveguide(port1_box.face('bottom'), 2)
model.mw.bc.RectangularWaveguide(port2_box.face('top'), 1)
# every other outer surface is a metal (PEC) wall by default

data = model.mw.run_sweep()
g = data.scalar.grid
f = g.freq
S11, S21, S12, S22 = [g.S(i, j) for i, j in ((1,1), (2,1), (1,2), (2,2))]
dB = lambda x: 20*np.log10(np.abs(x) + 1e-12)
print(' f(GHz)   S11     S21(IL)  S12(Iso)  S22   [dB]')
for k in range(len(f)):
    print('%6.1f %7.1f %8.2f %9.2f %7.1f' % (f[k]/1e9, dB(S11)[k], dB(S21)[k], dB(S12)[k], dB(S22)[k]))
np.savetxt('isolator_sparams.csv', np.column_stack([f/1e9, dB(S11), dB(S21), dB(S12), dB(S22)]),
           delimiter=',', header='freq_GHz,S11_dB,S21_dB,S12_dB,S22_dB', comments='')

if P['show']:
    from emerge.plot import plot_sp
    plot_sp(f, [S11, S21, S12, S22], labels=['S11', 'S21', 'S12', 'S22'], dblim=[-50, 0])

# ---------- Field-propagation animation ----------
def animate_fields(freq=10e9, frames=24, gif='isolator_fields_10GHz.gif'):
    """Animate E_y (x = 0 cut) and E_x (y = 0 cut) for excitation at port 1 and port 2."""
    import matplotlib
    if not P['show']:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    field = data.field.find(freq=freq)
    z_end = z + 8*mm                                  # far face of port 2
    zs = np.linspace(0.1*mm, z_end - 0.1*mm, 360)
    ts = np.linspace(-r, r, 70)
    Z, T = np.meshgrid(zs, ts)
    zero = np.zeros_like(Z)
    cuts = {}
    for port in (1, 2):
        field.excite_port(port)
        cuts[port, 'Ey'] = np.asarray(field.interpolate(zero, T, Z).Ey).reshape(Z.shape)
        cuts[port, 'Ex'] = np.asarray(field.interpolate(T, zero, Z).Ex).reshape(Z.shape)

    fig, axes = plt.subplots(2, 2, figsize=(12, 5.5), sharex=True, sharey=True)
    images = []
    for col, port in enumerate((1, 2)):
        vmax = np.nanpercentile(np.abs(np.r_[cuts[port, 'Ey'], cuts[port, 'Ex']]), 99)
        for row, (comp, label) in enumerate((('Ey', 'vertical E_y, y-z cut'),
                                             ('Ex', 'horizontal E_x, x-z cut'))):
            ax = axes[row, col]
            im = ax.imshow(np.real(cuts[port, comp]), origin='lower', aspect='auto', cmap='RdBu_r',
                           vmin=-vmax, vmax=vmax, extent=[0, z_end/mm, -r/mm, r/mm])
            ax.set_title('Port %d excited (%s): %s' % (port, 'forward, -->' if port == 1 else 'reverse, <--', label),
                         fontsize=9)
            images.append((im, cuts[port, comp]))
    for ax in axes[1]:
        ax.set_xlabel('z (mm)')
    for ax in axes[:, 0]:
        ax.set_ylabel('transverse (mm)')
    fig.tight_layout()

    def update(n):
        rot = np.exp(2j*np.pi*n/frames)               # one RF period
        for im, E in images:
            im.set_data(np.real(E*rot))
        return [im for im, _ in images]

    anim = FuncAnimation(fig, update, frames=frames, interval=80)
    anim.save(gif, writer=PillowWriter(fps=12), dpi=90)
    update(0)
    fig.savefig('isolator_fields_snapshot.png', dpi=90)
    if P['show']:
        plt.show()
    plt.close(fig)

if P['part'] == 'full' and P.get('anim', 1):
    animate_fields()
    if P['show']:                                     # rotating-phase 3D view in EMerge
        fld = data.field.find(freq=10e9)
        fld.excite_port(1)
        model.display.populate()
        model.display.animate().add_field(
            fld.grid(N=60_000).scalar('Ey', 'complex'), symmetrize=True)
        model.display.show()
