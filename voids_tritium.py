# How much tritium does a hot tungsten wall hold once voids have formed?
# Compares solid tungsten (with and without voids), a wall made of 20 nm strands, and a thin 20 nm skin on solid.
# Void sizes: measured in solid tungsten at 0.9 dpa, and from void_growth.py for the strands.
import warnings                                      # lets us hide messages we don't need
warnings.filterwarnings("ignore")                    # hide them
import csv                                           # for saving a table
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings (same wall as before) ----------
WALL = 0.01                                          # wall thickness in meters (1 cm)
AREA = 63                                            # wall area in square meters
W_ATOMS = 6.3e28                                     # tungsten atoms in one cubic meter of solid metal
PLASMA = 1e21                                        # fuel atoms hitting each square meter per second
STOP_DEPTH = 4.5e-9                                  # how deep they land in meters
DAY = 86400                                          # seconds in a day
YEAR = 365 * DAY                                     # seconds in a year
KB = 8.617e-5                                        # turns temperature into energy (eV per kelvin)
SLOW = 1e-3                                          # slows falling in AND escaping by 1000x so the solver keeps up
FALL_IN = 4.1e-7 / (1.1e-10**2 * 6 * W_ATOMS)        # how fast hydrogen falls into a trap
METAL = 0.41                                         # the sponge is 41% metal
NATURAL = [(1.3e-3, 0.87), (4.0e-4, 1.00)]           # traps already in tungsten (share of atoms, eV to escape)
WALL_SPOTS = 1.4e19                                  # places hydrogen can stick on each square meter of surface
OPEN_EV = 1.40                                       # open pore: hydrogen pairs up into gas and drifts out
SEALED_LOW, SEALED_HIGH = 1.80, 2.09                 # sealed void: energy to get back into the metal (1.80 from experiments, 2.09 from atom models)
VOIDS = 6.7e22                                       # voids per cubic meter (measured at 900 C)
TEMPS = [900, 1000, 1100, 1200]                      # temperatures in kelvin where voids are seen
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this

def void_trap(percent, ev):                            # turns "% of the metal that is void" into sticky spots
    radius = (3 * percent / 100 / (4 * np.pi * VOIDS)) ** (1 / 3)  # size of each void
    return (4 * np.pi * radius**2 * VOIDS * WALL_SPOTS / W_ATOMS, ev)  # wall area of all the voids

SOLID_LOW, SOLID_HIGH = void_trap(0.44, SEALED_LOW), void_trap(0.44, SEALED_HIGH)  # solid tungsten, measured
STRAND_LOW, STRAND_HIGH = void_trap(0.006, SEALED_LOW), void_trap(0.0084, SEALED_HIGH)  # 20 nm strands, from void_growth.py
PORES = (0.035, OPEN_EV)                             # open pore walls of 20 nm strands: 35,000 spots per million atoms
print(f"Sticky spots per million atoms: voids in solid {1e6 * SOLID_LOW[0]:,.0f}, "
      f"voids in 20 nm strands {1e6 * STRAND_LOW[0]:,.0f} to {1e6 * STRAND_HIGH[0]:,.0f}, open pores {1e6 * PORES[0]:,.0f}")

def run_wall(temp, layers):                          # layers = list of (thickness in meters, share that is metal, traps)
    speed = 4.1e-7 * np.exp(-0.39 / (KB * temp))     # how fast hydrogen moves at this temperature
    surface = PLASMA * STOP_DEPTH / speed            # moving hydrogen just under the surface
    points = np.concatenate([[0], np.geomspace(1e-9, 1e-5, 150), np.geomspace(1e-5, WALL, 800)])  # depths to track
    if len(layers) == 2:                             # extra points where the two layers meet
        edge = layers[0][0]
        points = np.concatenate([points, edge + np.geomspace(1e-9, WALL - edge, 300)[:-1], [edge]])
    model = F.HydrogenTransportProblem()             # start an empty simulation
    model.show_progress_bar = False                  # keep the screen clean
    model.mesh = F.Mesh1D(np.unique(np.round(points, 12)))  # give it the depths
    H = F.Species("H")                               # hydrogen that is free to move
    model.species, model.reactions, model.exports, regions, start = [H], [], [], [], 0.0
    for n, (thick, metal, traps) in enumerate(layers):  # each layer
        stuff = F.Material(D_0=metal * 4.1e-7, E_D=0.39)  # less metal means fewer paths
        region = F.VolumeSubdomain1D(id=n + 1, borders=[start, start + thick], material=stuff)
        regions.append(region); start += thick
        model.exports.append(F.TotalVolume(field=H, volume=region))  # count moving hydrogen
        for i, (share, energy) in enumerate(NATURAL + traps):  # each trap in this layer
            stuck = F.Species(f"stuck_{n}_{i}", mobile=False)  # hydrogen stuck in this trap
            empty = F.ImplicitSpecies(n=metal * share * W_ATOMS, others=[stuck])  # empty = all minus filled
            model.species.append(stuck)
            model.reactions.append(Rule(reactant=[H, empty], product=[stuck],  # falling in and escaping
                k_0=SLOW * FALL_IN, E_k=0.39, p_0=SLOW * 1e13, E_p=energy, volume=region))
            model.exports.append(F.TotalVolume(field=stuck, volume=region))  # count stuck hydrogen
    front, back = F.SurfaceSubdomain1D(id=8, x=0), F.SurfaceSubdomain1D(id=9, x=WALL)  # plasma side and steel side
    model.subdomains = regions + [front, back]
    model.boundary_conditions = [F.FixedConcentrationBC(subdomain=front, value=surface, species=H),  # plasma keeps it loaded
                                 F.FixedConcentrationBC(subdomain=back, value=0, species=H)]  # reaching the back = gone
    model.temperature = temp
    model.settings = F.Settings(atol=1e9, rtol=1e-10, final_time=YEAR)  # one year, strict accuracy
    model.settings.stepsize = F.Stepsize(initial_value=10, growth_factor=1.1, cutback_factor=0.6,
                                         target_nb_iterations=6, max_stepsize=2 * DAY)
    model.initialise(); model.run()
    atoms = sum(total.data[-1] for total in model.exports)  # all hydrogen per square meter
    return atoms * AREA * 0.5 / 6.022e23 * 3.016     # half the fuel is tritium: turn atoms into grams

# ---------- run everything ----------
SKIN = 1e-4                                          # skin thickness in meters (0.1 mm)
CASES = {                                            # name -> layers
    "solid, no voids": [(WALL, 1.0, [])],
    "solid with voids (low)": [(WALL, 1.0, [SOLID_LOW])],
    "solid with voids (high)": [(WALL, 1.0, [SOLID_HIGH])],
    "20 nm strands (low)": [(WALL, METAL, [PORES, STRAND_LOW])],
    "20 nm strands (high)": [(WALL, METAL, [PORES, STRAND_HIGH])],
    "0.1 mm skin on solid (high)": [(SKIN, METAL, [PORES, STRAND_HIGH]), (WALL - SKIN, 1.0, [SOLID_HIGH])]}
grams = {}                                           # empty place for results
print(f"\nGrams of tritium after 1 year\n{'':<34}" + "".join(f"{t:>9} K" for t in TEMPS))
for name, layers in CASES.items():                   # each wall
    grams[name] = [run_wall(t, layers) for t in TEMPS]  # each temperature
    print(f"{name:<34}" + "".join(f"{g:>11.3f}" for g in grams[name]), flush=True)

with open("voids_tritium.csv", "w", newline="") as f:  # save the table
    csv.writer(f).writerows([["wall"] + [f"{t}_K" for t in TEMPS]] + [[n] + [f"{v:.4g}" for v in g] for n, g in grams.items()])
fig, ax = plt.subplots(figsize=(8.5, 5))             # make a blank plot
ax.fill_between(TEMPS, grams["solid with voids (low)"], grams["solid with voids (high)"], color="#257de0", alpha=0.25, lw=0, label="solid tungsten with voids")
ax.plot(TEMPS, grams["solid with voids (high)"], color="#257de0", lw=1.5)
ax.plot(TEMPS, grams["solid, no voids"], color="#257de0", lw=1.5, ls="--", marker="o", ms=4, label="solid tungsten, no voids (what we assumed before)")
ax.fill_between(TEMPS, grams["20 nm strands (low)"], grams["20 nm strands (high)"], color="#00b894", alpha=0.35, lw=0, label="wall made of 20 nm strands")
ax.plot(TEMPS, grams["20 nm strands (high)"], color="#00b894", lw=1.5)
ax.set_yscale("log"); ax.set_xticks(TEMPS)
ax.set_yticks([0.001, 0.01, 0.1, 1, 10], ["0.001", "0.01", "0.1", "1", "10"])
ax.set_xlabel("Wall temperature (K)"); ax.set_ylabel("Tritium in the wall after 1 year (grams)")
ax.set_title("Voids trap a lot of tritium in hot solid tungsten")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e1e0d9", lw=0.8); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14))
fig.savefig("voids_tritium.png", dpi=150, bbox_inches="tight")
print("\nSaved voids_tritium.png and voids_tritium.csv")
