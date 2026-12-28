"""
WR-90 rectangular-waveguide E-plane hybrid (rat-race) ring using EMerge.

The mean circumference is 3*lambda_g/2 at 10 GHz. Port spacing is lambda_g/4
for 1-2, 2-3 and 3-4, and 3*lambda_g/4 for 4-1. With port 1 excited, ports 2
and 4 receive equal power in antiphase and port 3 is isolated.

E-plane layout: the 10.16 mm wall lies in the plane of the ring and the
22.86 mm wall is vertical (z). A 22.86 mm wall in the ring plane cannot fit,
because the ring radius is only about 9.5 mm.
"""
import emerge as em
import numpy as np
from emerge.plot import plot_sp

mm = 1e-3
GHz = 1e9
C0 = 299792458.0

# ---------- Design parameters ----------
f0 = 10.0 * GHz
f1 = 8.2 * GHz
f2 = 12.4 * GHz
NF = 15
RESOLUTION = 0.2          # mesh size in wavelengths

WG_A = 22.86 * mm
WG_B = 10.16 * mm
ARM_LENGTH = 20 * mm

SHOW_3D = True           # True opens 3D windows; close each one to continue


def guided_wavelength(frequency):
    """TE10 guided wavelength in WR-90."""
    fc = C0 / (2 * WG_A)
    return C0 / frequency / np.sqrt(1 - (fc / frequency) ** 2)


lambda_g = guided_wavelength(f0)
RING_RADIUS = 3 * lambda_g / (4 * np.pi)
# Series (E-plane) junctions need a ring impedance of Z0/sqrt(2), and waveguide
# impedance is proportional to the narrow-wall dimension.
RING_B = WG_B / np.sqrt(2)

model = em.Simulation("WR90_Hybrid_Ring")
model.check_version("3.0.0")

# ---------- Geometry (z = 0 ... WG_A) ----------
# Outer disc + four arms, minus the inner disc.
port_angles = np.deg2rad([0.0, 60.0, 120.0, 180.0])
port_radials = np.column_stack(
    (np.cos(port_angles), np.sin(port_angles), np.zeros_like(port_angles))
)

parts = [em.geo.Cylinder(RING_RADIUS + RING_B / 2, WG_A)]
for radial in port_radials:
    u = radial[:2]
    side = WG_B / 2 * np.array([-u[1], u[0]])
    start = RING_RADIUS * u
    end = (RING_RADIUS + ARM_LENGTH) * u
    corners = np.array([start - side, end - side, end + side, start + side])
    parts.append(
        em.geo.XYPolygon(corners[:, 0], corners[:, 1]).extrude(WG_A)
    )

hybrid_ring = em.geo.subtract(
    em.geo.unite(*parts),
    em.geo.Cylinder(RING_RADIUS - RING_B / 2, WG_A),
)

model.commit_geometry()
if SHOW_3D:
    model.view()

model.mw.set_frequency_range(f1, f2, NF)
model.mw.set_resolution(RESOLUTION)
model.generate_mesh()
if SHOW_3D:
    model.view(plot_mesh=True)

# Port order: 0, 60, 120, and 180 degrees around the ring.
port_endpoints = (RING_RADIUS + ARM_LENGTH) * port_radials + [0, 0, WG_A / 2]
ports = [
    model.mw.bc.RectangularWaveguide(
        hybrid_ring.face_from_anchor(
            em.Anchor(endpoint, _z=radial)
        ),
        port,
    )
    for port, endpoint, radial in zip(
        range(1, 5), port_endpoints, port_radials
    )
]

data = model.mw.run_sweep()

# ---------- S-parameters ----------
grid = data.scalar.grid
freq = grid.dense_f(401)
S = np.array(
    [[grid.model_S(i, j, freq) for j in range(1, 5)] for i in range(1, 5)]
)
dB = lambda x: 20 * np.log10(np.maximum(np.abs(x), 1e-12))

k0 = np.argmin(np.abs(freq - f0))
print(f"\nWR-90 hybrid ring at {freq[k0] / GHz:.3f} GHz")
print(f"lambda_g = {lambda_g / mm:.3f} mm")
print(f"ring radius = {RING_RADIUS / mm:.3f} mm")
print(f"ring circumference = {3 * lambda_g / 2 / mm:.3f} mm")
for port in range(1, 5):
    print(f"S{port}1 = {dB(S[port - 1, 0, k0]):7.2f} dB")
print(
    "Phase difference S21 - S41 = "
    f"{np.angle(S[1, 0, k0] / S[3, 0, k0], deg=True):7.2f} deg"
)

cols = [freq / GHz]
header = ["freq_GHz"]
for i in range(4):
    for j in range(4):
        cols.append(dB(S[i, j]))
        header.append(f"S{i + 1}{j + 1}_dB")

np.savetxt(
    "hybrid_ring_rw90_sparams.csv",
    np.column_stack(cols),
    delimiter=",",
    header=",".join(header),
    comments="",
)

plot_sp(
    freq,
    [dB(S[i, 0]) for i in range(4)],
    labels=["S11", "S21", "S31", "S41"],
    dblim=[-60, 6],
)

# ---------- Optional field visualization ----------
if SHOW_3D:
    field = data.field.find(freq=f0)
    field.set_excitations(1, 0, 0, 0)
    display = model.display
    display.populate(opacity=0.2)
    display.cbar("Hz").animate().add_field(
        field.cutplane(ds=0.6 * mm, z=WG_A / 2).scalar("Hz", "complex"),
        symmetrize=True,
    )
    display.show()
