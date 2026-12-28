import emerge as em
import numpy as np
from emerge.plot import plot_sp

# ---------- Fix for EMerge 3.0.10 with a biased (gyrotropic) ferrite ----------
# The assembler mirrors one triangle of every element matrix into the other, and
# the matrix goes to a complex-symmetric solver. Both are wrong for a ferrite:
# power is lost and no real circulation results. The two patches below correct it.
from emerge._emerge.physics.microwave.assembly import emr_microwave
from emerge._emerge.physics.microwave.simjob import SimJob

_builder = emr_microwave.curlcurl
_init = SimJob.__init__


class _GyrotropicBuilder:
    def _matrix_builder(self, *args):
        args = list(args)
        ur = args[7]
        dataE, dataB, rows, cols = _builder._matrix_builder(*args)
        # Same assembly with only the symmetric part of inverse(ur)
        inv = np.linalg.inv(np.moveaxis(ur, -1, 0))
        sym = np.linalg.inv((inv + inv.transpose(0, 2, 1)) / 2)
        args[7] = np.asarray(np.moveaxis(sym, 0, -1), dtype=ur.dtype, order="C")
        dataS = _builder._matrix_builder(*args)[0]
        full = np.array(dataE).reshape(-1, 20, 20)
        base = np.asarray(dataS).reshape(-1, 20, 20)
        i, j = np.tril_indices(20, -1)
        full[:, i, j] = 2 * base[:, i, j] - full[:, i, j]
        return full.ravel(), dataB, rows, cols


def _unsymmetric(self, *args, **kwargs):
    kwargs["symmetric"] = False
    _init(self, *args, **kwargs)


emr_microwave.curlcurl = _GyrotropicBuilder()
SimJob.__init__ = _unsymmetric


mm = 1e-3
GHz = 1e9

# WR-90 dimensions
wg_width = 22.86 * mm
wg_height = 10.16 * mm
arm_length = 40 * mm  # junction centre to port

# Frequency sweep
f1 = 8 * GHz
f2 = 12 * GHz
nf = 21

# Ferrite disk dimensions and gyrotropic permeability
ferrite_radius = 3.08 * mm  # tuned for 10 GHz
ferrite_er = 12.8
ferrite_mu = 1.0
ferrite_kappa = 0.272  # set by the DC bias field
# PTFE matching sleeve around the ferrite
sleeve_radius = 4.02 * mm
sleeve_er = 2.1

ferrite_ur = np.array(
    [
        [ferrite_mu, -1j * ferrite_kappa, 0],
        [1j * ferrite_kappa, ferrite_mu, 0],
        [0, 0, 1],
    ],
    dtype=complex,
)

model = em.Simulation("RW90_Circulator")
model.check_version("3.0.0")

# Three WR-90 arms are arranged at 120-degree intervals.
arm_angles = (210, 90, 330)
arms = []
for angle in arm_angles:
    cs = em.GCS.displace(0, 0, 0).rotate(em.ZAX, angle=angle)
    arm = em.geo.Box(
        wg_width,
        arm_length,
        wg_height,
        position=(0, arm_length / 2, 0),  # centre to port only
        alignment=em.CENTER,
        cs=cs,
        name=f"Arm_{angle}",
    )
    arms.append(arm)

junction = em.geo.unite(*arms)

# A gyrotropic ferrite disk is placed in the common junction.
ferrite_material = em.lib.Material(
    er=ferrite_er,
    ur=ferrite_ur,
    color="#c8a050",
    opacity=0.8,
    name="BiasedFerrite",
)
# Both cylinders fill the guide height, which runs from -b/2 to +b/2
base = em.GCS.displace(0, 0, -wg_height / 2)

sleeve = em.geo.Cylinder(
    radius=sleeve_radius,
    height=wg_height,
    cs=base,
    Nsections=32,
    name="MatchingSleeve",
).set_material(em.lib.Material(er=sleeve_er, name="PTFE"))

ferrite = (
    em.geo.Cylinder(
        radius=ferrite_radius,
        height=wg_height,
        cs=base,
        Nsections=32,
        name="FerriteDisk",
    )
    .set_material(ferrite_material)
    .prio_up()
    .prio_up()
)

model.commit_geometry()
model.mw.set_frequency_range(f1, f2, nf)
model.mw.set_resolution(0.2)  # lower value = finer mesh, more RAM
model.generate_mesh()



# Select each port face by its position at the end of the arm
def port_centre(angle):
    a = np.radians(angle)
    return (-arm_length * np.sin(a), arm_length * np.cos(a), 0.0)


for number, angle in enumerate(arm_angles, start=1):
    model.mw.bc.RectangularWaveguide(
        model.select.face.near(*port_centre(angle)), number
    )

data = model.mw.run_sweep()
grid = data.scalar.grid
freq = grid.freq

S11, S21, S31 = grid.S(1, 1), grid.S(2, 1), grid.S(3, 1)
dB = lambda x: 20 * np.log10(np.maximum(np.abs(x), 1e-6))
print("GHz    S11    S21    S31   power")
for k, fk in enumerate(freq):
    power = abs(S11[k]) ** 2 + abs(S21[k]) ** 2 + abs(S31[k]) ** 2
    print(f"{fk / GHz:4.1f} {dB(S11[k]):6.1f} {dB(S21[k]):6.1f} {dB(S31[k]):6.1f}  {power:.3f}")

plot_sp(
    freq,
    [grid.S(1, 1), grid.S(2, 1), grid.S(3, 1)],
    labels=["S11", "S21", "S31"],
    dblim=[-60, 3],
)

field = data.field.find(freq=10 * GHz)
model.display.populate()
model.display.cbar("|E|").animate().add_field(
    field.grid(N=200_000).scalar("Emag", "complex"),
    symmetrize=False,
)
model.display.show()
