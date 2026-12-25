import numpy as np

import emerge as em
from emerge.plot import plot_sp


mm = 1e-3
GHz = 1e9

# WR-90 dimensions and operating band
config = em.wg.WGConfig(em.wg.WGStandard.WR_90)
f1 = 9 * GHz
f0 = 10 * GHz
f2 = 11 * GHz
nf = 21

wall_thickness = 1 * mm
SHOW = True                      # set False to run without 3D windows

# Tuned design: two rows of 14 equal holes (28 in total).
hole_count = 14                  # holes per row, along the guide
hole_radius = 4.42 * mm
hole_spacing = 10.0 * mm         # about lambda_g/4 at 10 GHz
hole_offset = 6.2 * mm           # rows at x = -offset and x = +offset
hole_sections = 24
guide_length = 179 * mm

hole_overlap = 0.25 * mm
hole_z_positions = [
    guide_length / 2 + (index - (hole_count - 1) / 2) * hole_spacing
    for index in range(hole_count)
]

model = em.Simulation("Multi_Hole_Directional_Coupler")
model.check_version("3.0.0")

# Build the two WR-90 guide air volumes. Guide 2 is shifted by one guide
# height plus the common-wall thickness.
guide1 = em.wg.WGRect(guide_length, config)
guide2 = em.wg.WGRect(guide_length, config)
guide1_air = guide1.air
guide2_air = em.geo.translate(guide2.air, dy=config.b + wall_thickness)
guide2_center_y = config.b + wall_thickness + config.b / 2

# The common wall starts at the top of guide 1 and ends at the bottom of
# guide 2. The circular apertures are cut through this wall.
wall_origin_y = config.b / 2

holes = []
for z in hole_z_positions:
    for x in (-hole_offset, hole_offset):
        # Cylinder local +Z is rotated to global +Y.
        hole_cs = em.cs("xzy", origin=(x, wall_origin_y - hole_overlap, z))
        holes.append(em.geo.Cylinder(
            hole_radius,
            wall_thickness + 2 * hole_overlap,
            hole_cs,
            Nsections=hole_sections,
            name=f"Hole_{len(holes) + 1}",
        ))

# Everything outside the air volume is treated as PEC, so the common wall
# does not need to be drawn as a separate solid.
# Fuse both guide air volumes and all aperture volumes into one air domain.
air = em.geo.add(guide1_air, guide2_air)
for hole in holes:
    air = em.geo.add(air, hole)

model.commit_geometry()
if SHOW:
    model.view()

model.mw.set_frequency_range(f1, f2, nf)
model.mw.set_resolution(0.15)

model.generate_mesh()
if SHOW:
    model.view(plot_mesh=True)

# Port 1/2 are the main-guide input/output. Port 3/4 are the coupled-guide
# input/output. Port 4 is the -3 dB coupled port and port 3 is isolated.
port1 = model.mw.bc.RectangularWaveguide(
    model.select.face.near(0, 0, 0),
    1,
    mode=(1, 0),
    mode_type="TE",
)
port2 = model.mw.bc.RectangularWaveguide(
    model.select.face.near(0, 0, guide_length),
    2,
    mode=(1, 0),
    mode_type="TE",
)
port3 = model.mw.bc.RectangularWaveguide(
    model.select.face.near(0, guide2_center_y, 0),
    3,
    mode=(1, 0),
    mode_type="TE",
)
port4 = model.mw.bc.RectangularWaveguide(
    model.select.face.near(0, guide2_center_y, guide_length),
    4,
    mode=(1, 0),
    mode_type="TE",
)

data = model.mw.run_sweep(frequency_groups=4)
grid = data.scalar.grid

S = [np.ravel(grid.S(i, 1)) for i in range(1, 5)]
dB = [20 * np.log10(np.abs(v) + 1e-12) for v in S]
freq = np.ravel(grid.freq)

print(" f/GHz    S11     S21     S31     S41")
for k, f in enumerate(freq):
    print(f"{f / GHz:6.2f} " + " ".join(f"{d[k]:7.2f}" for d in dB))

if SHOW:
    plot_sp(
        grid.freq,
        [grid.S(1, 1), grid.S(2, 1), grid.S(3, 1), grid.S(4, 1)],
        labels=["S11", "S21 (through)", "S31 (isolated)", "S41 (coupled)"],
        dblim=[-60, 3],
    )

    field = data.field.find(freq=f0)
    field.set_excitations(1, 0, 0, 0)
    display = model.display
    display.populate()
    display.cbar("E").animate().add_field(
        field.grid(N=20000).vector("E", "complex"),
        symmetrize=False,
    )
    display.show()