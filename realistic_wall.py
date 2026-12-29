# The most realistic wall yet: hot plasma side, colder back, voids in the metal, and fuel gas inside the open pores.
# Question: how thick should a layer of 20 nm strands be on top of solid tungsten?
import warnings                                      # lets us hide messages we don't need
warnings.filterwarnings("ignore")                    # hide them
import csv                                           # for saving a table
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import ufl                                           # lets us write formulas FESTIM understands
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- heat ----------
FRONT = 900                                          # temperature of the plasma side in kelvin (hottest that 20 nm strands can take)
AREA = 63                                            # wall area in square meters
HEAT = 140e6 / 5 / AREA                              # watts per square meter: 1/5 of your tokamak's 140 MW stays in the plasma, then hits the wall
K_SOLID = 120                                        # how well solid tungsten carries heat at 900 K (W per meter per kelvin)
METAL = 0.41                                         # the sponge is 41% metal
K_SPONGE = K_SOLID * METAL**1.5 * 0.84               # sponge: fewer and longer paths, plus thin strands slow the electrons a bit
print(f"Heat hitting the wall: {HEAT / 1e6:.2f} MW per square meter")
print(f"Temperature drop per mm: solid {HEAT / K_SOLID / 1000:.1f} K, sponge {HEAT / K_SPONGE / 1000:.1f} K")

# ---------- hydrogen settings (same as voids_tritium.py) ----------
WALL, W_ATOMS, PLASMA, STOP_DEPTH = 0.01, 6.3e28, 1e21, 4.5e-9  # 1 cm wall, atoms per m3, fuel per m2 per second, landing depth
DAY, YEAR, KB, SLOW = 86400, 365 * 86400, 8.617e-5, 1e-3        # time, energy per kelvin, solver slow-down
FALL_IN = 4.1e-7 / (1.1e-10**2 * 6 * W_ATOMS)        # how fast hydrogen falls into a trap
NATURAL = [(1.3e-3, 0.87), (4.0e-4, 1.00)]           # traps already in tungsten
SEALED = {"low": 1.80, "high": 2.09}                 # energy to leave a sealed void in eV (low = experiments, high = atom models)
VOID_SPOTS = {"low": 67e-6, "high": 84e-6}          # void spots in 20 nm strands (share of atoms, from voids_tritium.py)
SOLID_SPOTS = 1172e-6                                # void spots in solid tungsten
PORES = (0.035, 1.40)                                # open pore walls of 20 nm strands
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this

def run_wall(sponge_mm, guess):                      # fuel moving through the metal: sponge thickness in mm, "low" or "high" guess
    edge = sponge_mm / 1000                          # where the sponge ends
    drop_sponge, drop_solid = HEAT / K_SPONGE, HEAT / K_SOLID  # kelvin lost per meter
    speed = 4.1e-7 * np.exp(-0.39 / (KB * FRONT))    # how fast hydrogen moves at the front
    surface = PLASMA * STOP_DEPTH / speed            # moving hydrogen just under the surface
    points = np.concatenate([[0], np.geomspace(1e-9, 1e-5, 150), np.geomspace(1e-5, WALL, 800)])  # depths to track
    if 0 < edge < WALL:                              # extra points where the layers meet
        points = np.concatenate([points, edge + np.geomspace(1e-9, WALL - edge, 300)[:-1], [edge]])
    model = F.HydrogenTransportProblem()             # start an empty simulation
    model.show_progress_bar = False                  # keep the screen clean
    model.mesh = F.Mesh1D(np.unique(np.round(points, 12)))
    H = F.Species("H")                               # hydrogen that is free to move
    model.species, model.reactions, model.exports, regions = [H], [], [], []
    layers = []                                      # (start, end, share that is metal, traps)
    if edge > 0:
        layers.append((0, edge, METAL, [PORES, (VOID_SPOTS[guess], SEALED[guess])]))
    if edge < WALL:
        layers.append((edge, WALL, 1.0, [(SOLID_SPOTS, SEALED[guess])]))
    for n, (start, end, metal, traps) in enumerate(layers):
        region = F.VolumeSubdomain1D(id=n + 1, borders=[start, end], material=F.Material(D_0=metal * 4.1e-7, E_D=0.39))
        regions.append(region)
        model.exports.append(F.TotalVolume(field=H, volume=region))  # count moving hydrogen
        for i, (share, energy) in enumerate(NATURAL + traps):
            stuck = F.Species(f"stuck_{n}_{i}", mobile=False)  # hydrogen stuck in this trap
            empty = F.ImplicitSpecies(n=metal * share * W_ATOMS, others=[stuck])  # empty = all minus filled
            model.species.append(stuck)
            model.reactions.append(Rule(reactant=[H, empty], product=[stuck],
                k_0=SLOW * FALL_IN, E_k=0.39, p_0=SLOW * 1e13, E_p=energy, volume=region))
            model.exports.append(F.TotalVolume(field=stuck, volume=region))  # count stuck hydrogen
    front, back = F.SurfaceSubdomain1D(id=8, x=0), F.SurfaceSubdomain1D(id=9, x=WALL)
    model.subdomains = regions + [front, back]
    model.boundary_conditions = [F.FixedConcentrationBC(subdomain=front, value=surface, species=H),
                                 F.FixedConcentrationBC(subdomain=back, value=0, species=H)]
    model.temperature = lambda x: ufl.conditional(x[0] < edge, FRONT - drop_sponge * x[0],  # cools through the sponge
                                                  FRONT - drop_sponge * edge - drop_solid * (x[0] - edge))  # then the solid
    model.settings = F.Settings(atol=1e9, rtol=1e-10, final_time=YEAR)
    model.settings.stepsize = F.Stepsize(initial_value=10, growth_factor=1.1, cutback_factor=0.6,
                                         target_nb_iterations=6, max_stepsize=2 * DAY)
    model.initialise(); model.run()
    edge_temp = FRONT - drop_sponge * edge           # temperature where the sponge ends
    grams = sum(t.data[-1] for t in model.exports) * AREA * 0.5 / 6.022e23 * 3.016  # tritium in grams
    return grams, edge_temp, edge_temp - drop_solid * (WALL - edge)

# ---------- fuel gas inside the open pores ----------
# Gas molecules hit the pore walls, split into atoms and stick. Two atoms have to meet to leave again.
# At steady state the number arriving equals the number leaving, which tells us how full the walls are.
SPOTS = 1.4e19                                       # sticky spots per square meter of pore wall
MOLECULE = 5 * 1.6605e-27                            # mass of one deuterium-tritium molecule in kg
GAS_CASES = {"low": (0.01, 1.35, 0.1),               # gas pressure in pascals, energy to leave the wall in eV, chance of sticking
             "middle": (0.03, 1.42, 0.1),
             "high": (0.1, 1.51, 0.5)}

def gas_in_pores(sponge_mm, case):                   # tritium stuck to pore walls in grams
    pressure, energy, stick = GAS_CASES[case]        # settings for this case
    depth = (np.arange(500) + 0.5) / 500 * sponge_mm / 1000  # 500 depths through the sponge in meters
    temp = FRONT - HEAT / K_SPONGE * depth           # colder the deeper you go
    arriving = stick * pressure / np.sqrt(2 * np.pi * MOLECULE * 1.38e-23 * temp)  # molecules that stick per m2 per second
    leaving = 1e13 * SPOTS * np.exp(-energy / (KB * temp))  # molecules leaving per m2 per second if the wall were full
    ratio = np.sqrt(arriving / leaving)              # square root because atoms leave in pairs
    full = ratio / (1 + ratio)                       # share of sticky spots that are taken
    atoms = np.mean(full) * PORES[0] * METAL * W_ATOMS * sponge_mm / 1000  # stuck atoms per m2 of wall
    return atoms * AREA * 0.5 / 6.022e23 * 3.016     # tritium in grams

# ---------- run everything ----------
SPONGE = [0, 0.1, 1, 2, 3, 5, 10]                    # sponge thickness in mm (0 = all solid, 10 = all sponge)
rows = []                                            # results go here
print(f"\nTritium after 1 year in a 1 cm wall, plasma side at {FRONT} K")
print(f"{'Sponge layer':<14}{'Through the metal':>20}{'Gas in the pores':>20}{'Both together':>20}{'Coldest strand':>17}")
for mm in SPONGE:
    low, edge_t, back_t = run_wall(mm, "low")        # low guess for voids
    high, _, _ = run_wall(mm, "high")                # high guess for voids
    gas = [gas_in_pores(mm, c) for c in GAS_CASES] if mm else [0, 0, 0]  # low, middle, high
    both = [low + gas[0], (low + high) / 2 + gas[1], high + gas[2]]  # low, middle, high. Counts the pore walls twice, so it is a bit too high (under 1 g for 1 mm)
    rows.append([mm, *[f"{v:.3f}" for v in (low, high, *gas, *both)], f"{edge_t:.0f}", f"{back_t:.0f}"])  # save the row
    print(f"{f'{mm} mm':<14}{f'{low:.1f} to {high:.1f} g':>20}{f'{gas[0]:.1f} to {gas[2]:.1f} g' if mm else '-':>20}{f'{both[0]:.1f} to {both[2]:.1f} g':>20}"
          f"{f'{edge_t:.0f} K' if mm else '-':>17}", flush=True)
with open("realistic_wall.csv", "w", newline="") as f:  # save the table
    csv.writer(f).writerows([["sponge_mm", "metal_low_g", "metal_high_g", "gas_low_g", "gas_middle_g", "gas_high_g", "both_low_g", "both_middle_g", "both_high_g", "coldest_strand_K", "back_K"]] + rows)

# ---------- plot ----------
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.titlelocation": "left"})  # readable text
fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 5.2))  # two plots side by side
depth = np.linspace(0, 10, 200)                      # depth in mm
for mm, color, dash, name, spot in ((0, "#257de0", "-", "all solid", (4.4, 889)), (1, "#00806a", "--", "1 mm of strands on solid", (3.5, 848)),
                              (10, "#c94f12", ":", "all strands", (6.4, 800))):
    t = np.where(depth < mm, FRONT - HEAT / K_SPONGE * depth / 1000,  # cools fast in the strands
                 FRONT - HEAT / K_SPONGE * mm / 1000 - HEAT / K_SOLID * (depth - mm) / 1000)  # and slowly in the solid
    left.plot(depth, t, color=color, ls=dash, lw=2.5)  # one line per wall
    left.text(*spot, name, color=color)              # name it next to the line
left.set_xlabel("Depth from the plasma side (mm)"); left.set_ylabel("Temperature (K)")
left.set_title("Strands carry heat badly, so the back gets cold")
solid = [float(v) for v in rows[0][1:3]]             # tritium in the all-solid wall
right.axhspan(*solid, color="#257de0", alpha=0.25, lw=0)  # blue band for solid tungsten
right.text(-0.2, solid[1] * 1.12, "all solid tungsten", color="#1c5fae")
for i, r in enumerate(rows[1:]):                     # every strand layer
    lo, mid, hi = (float(v) for v in r[6:9])         # fuel in the metal plus gas in the pores
    right.plot([i, i], [lo, hi], color="#00806a", lw=6, solid_capstyle="butt", alpha=0.45, label="low to high guess" if i == 0 else None)
    right.plot(i, mid, "o", color="#00806a", ms=9, label="middle guess" if i == 0 else None)
right.set_yscale("log"); right.set_ylim(4, 500)      # each step up is 10 times more
right.set_yticks([5, 10, 20, 50, 100, 200], ["5", "10", "20", "50", "100", "200"]); right.minorticks_off()
right.set_xticks(range(len(SPONGE) - 1), [str(m) for m in SPONGE[1:]])
right.set_xlabel("Thickness of the strand layer (mm), 1 cm wall"); right.set_ylabel("Tritium after 1 year (g)")
right.set_title("1 to 3 mm: about half, if there isn't too much gas")
right.legend(frameon=False, loc="upper left")
for ax in (left, right):                             # clean look
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e1e0d9", lw=0.8); ax.set_axisbelow(True)
fig.tight_layout(); fig.savefig("realistic_wall.png", dpi=150)
print("\nSaved realistic_wall.png and realistic_wall.csv")
