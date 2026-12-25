import emerge as em
from emerge.plot import plot_sp


mm = 1e-3
GHz = 1e9

arm_length = 50 * mm

model = em.Simulation("RW90_Eturn")

# Build an E-plane turn from the waveguide assembly API. The input arm
# runs along -Z and the output arm runs along +Y.
config = em.wg.WGConfig(em.wg.WGStandard.WR_90)
bend = em.wg.WGETurnRound(config)
arm_z = em.wg.WGRect(2*arm_length, config)
arm_y = em.wg.WGRect(arm_length, config)

arm_z.back.place(bend.front)
arm_y.front.place(bend.back)

model.commit_geometry()
model.view(face_labels=True)

model.mw.set_frequency_range(8 * GHz, 12 * GHz, 21)
model.generate_mesh()
model.view(plot_mesh=True)

# Both ports excite the dominant TE10 mode.
port1 = model.mw.bc.RectangularWaveguide(
    arm_z.face("front"),
    1,
    mode=(1, 0),
    mode_type="TE",
)
port2 = model.mw.bc.RectangularWaveguide(
    arm_y.face("back"),
    2,
    mode=(1, 0),
    mode_type="TE",
)

data = model.mw.run_sweep()
grid = data.scalar.grid

plot_sp(
    grid.freq,
    [grid.S(1, 1), grid.S(2, 1)],
    labels=["S11", "S21"],
    dblim=[-70, 3],
)

field = data.field.find(freq=10 * GHz)
display = model.display
display.populate()
display.cbar("E").animate().add_field(
    field.grid(N=20000).vector("E", "complex"),
    symmetrize=False,
)
display.show()
