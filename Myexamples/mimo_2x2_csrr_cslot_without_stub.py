# 4-port (2x2) MIMO slot antenna, built from the single-element slot antenna.
# Each element is rotated 90 deg from its neighbour (pinwheel layout) for isolation.
# Each element also has a C-shaped slot (in the ground) and a matching section; no stub.
import emerge as em
import numpy as np
from emerge.plot import plot_sp, plot

mm = 0.001  # meters per millimeter
GHz = 1e9

f1 = 2.6 * GHz
f2 = 4.4 * GHz
f0 = 3.3 * GHz

SHOW_3D = True  # set False to skip the 3D windows

# ---------- Element (same dimensions as the single antenna) ----------
L_slot_1 = 3.0 * mm      # retuned for C-slot + stub (was 2.75)
L_slot_2 = 9.2 * mm      # retuned for C-slot + stub (was 9.9)
L_slot_3 = 7.9 * mm     # retuned with CSRRs
W_slot = 1 * mm
F_width = 2 * mm
F_length = 18 * mm
EL = 20 * mm          # element cell size
SUB_height = 0.8 * mm

# ---------- C-shaped slot (ground), wraps the end of slot 2, opens toward the feed ----------
USE_CSLOT = True
CS_W = 1.2 * mm       # width of the etched C
CS_GAP_X = 0.5 * mm   # metal between end of slot 2 and the back of the C
CS_GAP_Y = 0.8 * mm   # metal between slot 2 and each arm of the C

# ---------- Stub on the feed line, on the side opposite the C ----------
USE_STUB = False    # stub removed; matching section kept
ST_W = 2.5 * mm       # how far it sticks out from the feed
ST_L = 2.0 * mm       # length along the feed
ST_POS = 12.8 * mm    # distance from board edge to the near side of the stub

# ---------- Matching section on each feed (quarter-wave style) ----------
USE_MATCH = True      # set False for the original antenna
MT_W = 3 * mm       # width of the matching section (rest of the feed stays F_width)
MT_POS = 15 * mm     # distance from board edge to the start of the section
MT_L = 2 * mm       # length of the section

# ---------- MIMO layout ----------
GAP = 8 * mm          # spacing between element cells (room for the CSRRs)
BOARD = 2 * EL + GAP  # 48 mm x 48 mm
C = (EL + GAP) / 2    # element centre offset from board centre
MARGIN = 20 * mm      # air around board (about lambda/4 at 3.3 GHz)

# ---------- Periodic CSRR array in the ground, between adjacent elements ----------
USE_CSRR = True       # set False for the reference case without CSRRs
CSRR_W = 6.0 * mm     # outer size across the gap
CSRR_H = 6.0 * mm     # outer size along the gap
CSRR_C = 0.4 * mm     # width of each etched ring
CSRR_D = 0.4 * mm     # metal left between the two rings
CSRR_G = 0.5 * mm     # split (metal bridge) in each ring
CSRR_R = [7.4 * mm, 13.9 * mm, 20.4 * mm]  # cell centres from board centre

# (centre x, centre y, number of 90-deg CCW rotations) for ports 1..4
ELEMENTS = [(-C, -C, 0), (C, -C, 1), (C, C, 2), (-C, C, 3)]
PORTS = [1, 2, 3, 4]


def rot(x, y, k):
    """Rotate (x, y) by k*90 degrees CCW."""
    for _ in range(k):
        x, y = -y, x
    return x, y


def rect(x, y, w, h, z, cx, cy, k):
    """XY rectangle given in element coordinates, then rotated and moved."""
    ax, ay = rot(x, y, k)
    bx, by = rot(x + w, y + h, k)
    return em.geo.XYPlate(
        abs(bx - ax), abs(by - ay), position=(cx + min(ax, bx), cy + min(ay, by), z)
    )


def ring_pieces(xc, yc, w, h, c, g, split_top):
    """Five rectangles (x, y, width, height) that form one split ring slot."""
    l, r, b, t = xc - w / 2, xc + w / 2, yc - h / 2, yc + h / 2
    half = (w - g) / 2
    ys, yf = (t - c, b) if split_top else (b, t - c)  # split side, full side
    return [
        (l, ys, half, c),
        (r - half, ys, half, c),
        (l, yf, w, c),
        (l, b, c, h),
        (r - c, b, c, h),
    ]


model = em.Simulation("Slot_MIMO_2x2_CSRR")

substrate = em.geo.Box(BOARD, BOARD, SUB_height, position=(-BOARD / 2, -BOARD / 2, 0))
substrate.set_material(em.lib.DIEL_FR4)

# One common (connected) ground plane for all four elements
ground = em.geo.XYPlate(BOARD, BOARD, position=(-BOARD / 2, -BOARD / 2, 0))
ground.set_material(em.lib.PEC)

feeds, port_faces = [], []
x0, y0 = -F_width / 2, -EL / 2
for cx, cy, k in ELEMENTS:
    if USE_MATCH:
        dx = (F_width - MT_W) / 2  # keeps the section centred on the feed
        end = MT_POS + MT_L
        parts = [(x0, y0, F_width, MT_POS),
                 (x0 + dx, y0 + MT_POS, MT_W, MT_L),
                 (x0, y0 + end, F_width, F_length - end)]
        # keep the stub connected if the section is narrower than the feed
        lo, hi = max(MT_POS, ST_POS), min(end, ST_POS + ST_L)
        if USE_STUB and dx > 0 and hi > lo:
            parts.append((x0, y0 + lo, dx, hi - lo))
    else:
        parts = [(x0, y0, F_width, F_length)]
    for px_, py_, w, h in parts:
        feed = rect(px_, py_, w, h, SUB_height, cx, cy, k)
        feed.set_material(em.lib.PEC)
        feeds.append(feed)

    if USE_STUB:
        stub = rect(x0 - ST_W, y0 + ST_POS, ST_W, ST_L, SUB_height, cx, cy, k)
        stub.set_material(em.lib.PEC)
        feeds.append(stub)

    slots = [
        (x0, y0, W_slot, L_slot_1),                        # slot 1
        (x0, y0 + L_slot_1, L_slot_2, W_slot),             # slot 2
        (x0 - L_slot_3, y0 + L_slot_1, L_slot_3, W_slot),  # slot 3
    ]
    if USE_CSLOT:
        cs_left = x0 + F_width                                   # feed edge
        cs_right = x0 + L_slot_2 + CS_GAP_X + CS_W               # outer back edge
        cs_bot = y0 + L_slot_1 - CS_GAP_Y - CS_W                 # outer edge, board-edge side
        cs_top = y0 + L_slot_1 + W_slot + CS_GAP_Y + CS_W        # outer edge, inner side
        slots += [
            (cs_left, cs_bot, cs_right - cs_left, CS_W),         # lower arm
            (cs_left, cs_top - CS_W, cs_right - cs_left, CS_W),  # upper arm
            (cs_right - CS_W, cs_bot + CS_W, CS_W, cs_top - cs_bot - 2 * CS_W),  # back
        ]
    for sx, sy, w, h in slots:
        ground = em.geo.subtract(ground, rect(sx, sy, w, h, 0, cx, cy, k))

    # Lumped port at the end of the feed line, rotated with the element
    px, py = rot(x0, y0 + F_length, k)
    ux, uy = rot(F_width, 0, k)
    port_faces.append(
        em.geo.Plate(
            np.array([cx + px, cy + py, 0]),
            np.array([ux, uy, 0]),
            np.array([0, 0, SUB_height]),
        )
    )

# CSRR cells: one row on each of the four arms between neighbouring elements
if USE_CSRR:
    step = 2 * (CSRR_C + CSRR_D)
    for k in range(4):
        for r in CSRR_R:
            pieces = ring_pieces(0, -r, CSRR_W, CSRR_H, CSRR_C, CSRR_G, False)
            pieces += ring_pieces(
                0, -r, CSRR_W - step, CSRR_H - step, CSRR_C, CSRR_G, True
            )
            for px_, py_, w, h in pieces:
                ground = em.geo.subtract(ground, rect(px_, py_, w, h, 0, 0, 0, k))

side = BOARD + 2 * MARGIN
air = em.geo.Box(
    side, side, 2 * MARGIN, position=(-side / 2, -side / 2, -MARGIN)
)

model.commit_geometry()
if SHOW_3D:
    model.view()

model.mw.set_resolution(0.2)
model.mw.set_frequency_range(f1, f2, 19)
model.generate_mesh()
if SHOW_3D:
    model.view(plot_mesh=True)

abc = air.boundary()
model.mw.bc.AbsorbingBoundary(abc)
for n, face in zip(PORTS, port_faces):
    model.mw.bc.LumpedPort(
        face, n, width=F_width, height=SUB_height, direction=(0, 0, 1), Z0=50.0
    )

model.adaptive_mesh_refinement(frequency=f0, max_steps=6)
data = model.mw.run_sweep()

# ---------- S-parameters ----------
g = data.scalar.grid
f = g.dense_f(401)
S = np.array([[g.model_S(i, j, f) for j in PORTS] for i in PORTS])  # [i, j, freq]
dB = lambda x: 20 * np.log10(np.maximum(np.abs(x), 1e-12))


def ecc_s(i, j):
    """ECC from S-parameters (assumes lossless antenna: only indicative on FR4)."""
    num = np.abs(np.sum(np.conj(S[:, i]) * S[:, j], axis=0)) ** 2
    den = (1 - np.sum(np.abs(S[:, i]) ** 2, axis=0)) * (
        1 - np.sum(np.abs(S[:, j]) ** 2, axis=0)
    )
    return num / den


# TARC with all ports fed with equal amplitude and phase
tarc = np.sqrt(np.sum(np.abs(S.sum(axis=1)) ** 2, axis=0) / len(PORTS))

# ---------- ECC from far field (use these values in the paper) ----------
field = data.field.find(freq=f0)
patterns = {}
for n in PORTS:
    field.excite_port(n)
    patterns[n] = field.farfield_3d(abc)


def overlap(a, b):
    dot = sum(
        np.asarray(getattr(a.E, c)) * np.conj(np.asarray(getattr(b.E, c))) for c in "xyz"
    )
    return np.sum(dot * np.sin(a.theta))


k0 = np.argmin(np.abs(f - f0))
print(f"\nResults at {f[k0] / GHz:.3f} GHz")
for n in PORTS:
    print(f"S{n}{n} = {dB(S[n-1, n-1, k0]):7.2f} dB")
for n in PORTS[1:]:
    a, b = patterns[1], patterns[n]
    ecc = abs(overlap(a, b)) ** 2 / (overlap(a, a).real * overlap(b, b).real)
    print(
        f"S{n}1 = {dB(S[n-1, 0, k0]):7.2f} dB | ECC(1,{n}) = {ecc:.4f} "
        f"| DG = {10 * np.sqrt(1 - min(ecc, 1)):.3f} dB"
    )
print(f"TARC = {dB(tarc[k0]):.2f} dB")

# ---------- Plots ----------
plot_sp(f, [S[n, n] for n in range(4)],
        labels=["S11", "S22", "S33", "S44"], dblim=[-40, 0])
plot_sp(f, [S[n, 0] for n in range(1, 4)],
        labels=["S21", "S31", "S41"], dblim=[-50, 0])
plot(f / GHz, [ecc_s(0, 1), ecc_s(0, 2)], labels=["ECC 1-2", "ECC 1-3"],
     xlabel="Frequency (GHz)", ylabel="ECC (from S)")
plot(f / GHz, dB(tarc), xlabel="Frequency (GHz)", ylabel="TARC (dB)")

# Save the full S-matrix for Origin / Excel
cols, header = [f / GHz], ["freq_GHz"]
for i in range(4):
    for j in range(4):
        cols.append(dB(S[i, j]))
        header.append(f"S{i+1}{j+1}_dB")
tag = ("_csrr" if USE_CSRR else "") + ("_cslot" if USE_CSLOT else "") + ("_stub" if USE_STUB else "") + ("_match" if USE_MATCH else "")
np.savetxt(f"mimo{tag or '_ref'}_sparams.csv", np.column_stack(cols), delimiter=",",
           header=",".join(header), comments="")

# ---------- 3D gain pattern, port 1 excited ----------
if SHOW_3D:
    field.excite_port(1)
    ff = field.farfield_3d(abc)
    display = model.display
    display.populate()
    display.add_farfield3d(
        ff, "gain.norm", "abs", dB=True, dBfloor=-20, rmax=15 * mm, opacity=0.5
    )
    display.animate().add_field(
        field.grid(N=500_000).scalar("Ez", "complex"), symmetrize=True
    )
    display.show()
