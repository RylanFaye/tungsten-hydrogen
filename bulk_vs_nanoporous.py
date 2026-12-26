# Which tungsten holds more fuel after a year: bulk or nanoporous?
# Vacancy counts come from the KMC in tungsten-radiation-damage (0.015 dpa, 10 nm strands).
import warnings                                      # lets us hide messages we don't need
warnings.filterwarnings("ignore")                    # hide them
import csv                                           # for saving a table
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings (same wall as wall_hydrogen.py) ----------
WALL = 0.01                                          # wall thickness in meters (1 cm)
AREA = 63                                            # wall area in square meters
W_ATOMS = 6.3e28                                     # tungsten atoms in one cubic meter of solid metal
PLASMA = 1e21                                        # fuel atoms hitting each square meter per second
STOP_DEPTH = 4.5e-9                                  # how deep they land in meters
DAY = 86400                                          # seconds in a day
YEAR = 365 * DAY                                     # seconds in a year
KB = 8.617e-5                                        # turns temperature into energy (eV per kelvin)
SLOW = 1e-3                                          # slows falling in AND escaping by 1000x so the solver keeps up
NATURAL = [(1.3e-3, 0.87), (4.0e-4, 1.00)]           # traps already in tungsten (share of atoms, eV to escape)
VACANCY_EV = 1.43                                    # energy to escape a vacancy
PORE_WALLS = (0.070, 1.40)                           # sticky spots on 10 nm strands: 70,000 per million atoms, about 1.4 eV
METAL = {"bulk": 1.0, "nano": 0.41}                  # the KMC sponge is only 41% metal, the rest is empty space
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this

# ---------- your KMC results: vacancies per million atoms ----------
TEMPS = [600, 700, 750, 800, 850, 900, 950, 1000]    # wall temperatures in kelvin
KMC = {                                              # one block for each KMC assumption
    "vacancies move alone": {                        # vacancies don't stick to each other
        "bulk": [1253, 1099, 987, 836, 820, 666, 502, 300],  # bulk tungsten
        "nano": [13019, 5503, 1027, 145, 7, 0, 0, 0]},  # nanoporous tungsten
    "vacancies form clusters": {                     # vacancies stick together (0.3 eV per bond)
        "bulk": [1294, 1179, 1121, 1217, 1278, 1373, 1248, 722],  # bulk tungsten
        "nano": [12985, 12240, 10649, 11455, 8946, 5405, 1560, 220]}}  # nanoporous tungsten

def run_wall(temp, traps, metal):                    # runs one wall for one year, returns grams of tritium
    speed = 4.1e-7 * np.exp(-0.39 / (KB * temp))     # how fast hydrogen moves at this temperature
    surface = PLASMA * STOP_DEPTH / speed            # moving hydrogen just under the surface
    points = np.concatenate([[0],                    # depths to track, starting at the surface
        np.geomspace(1e-9, 1e-5, 150),               # very close together near the plasma side
        np.geomspace(1e-5, WALL, 600)[1:]])          # spreading out deeper in the wall
    model = F.HydrogenTransportProblem()             # start an empty simulation
    model.show_progress_bar = False                  # keep the screen clean
    model.mesh = F.Mesh1D(points)                    # give it the depths
    tungsten = F.Material(D_0=4.1e-7, E_D=0.39)      # how hydrogen moves in tungsten
    wall = F.VolumeSubdomain1D(id=1, borders=[0, WALL], material=tungsten)  # the wall
    hot_side = F.SurfaceSubdomain1D(id=1, x=0)       # side facing the plasma
    cool_side = F.SurfaceSubdomain1D(id=2, x=WALL)   # side touching the steel
    model.subdomains = [wall, hot_side, cool_side]   # add them
    H = F.Species("H")                               # hydrogen that is free to move
    model.species = [H]                              # add it
    model.reactions = []                             # empty list for the trapping rules
    for i, (share, energy) in enumerate(t for t in traps if t[0] > 0):  # each trap that exists
        stuck = F.Species(f"stuck_{i}", mobile=False)  # hydrogen stuck in this trap
        empty = F.ImplicitSpecies(n=share * W_ATOMS, others=[stuck])  # empty traps = all traps minus filled ones
        model.species.append(stuck)                  # add it
        model.reactions.append(Rule(                 # the rule for getting stuck and escaping
            reactant=[H, empty], product=[stuck],    # free hydrogen + empty trap = stuck hydrogen
            k_0=SLOW * 4.1e-7 / (1.1e-10**2 * 6 * W_ATOMS), E_k=0.39,  # falling in
            p_0=SLOW * 1e13, E_p=energy, volume=wall))  # escaping
    model.boundary_conditions = [                    # what happens at the two sides
        F.FixedConcentrationBC(subdomain=hot_side, value=surface, species=H),  # plasma keeps this side loaded
        F.FixedConcentrationBC(subdomain=cool_side, value=0, species=H)]  # anything reaching the back leaves
    model.temperature = temp                         # same temperature all the way through
    totals = [F.TotalVolume(field=s, volume=wall) for s in model.species]  # record totals
    model.exports = totals                           # save them
    model.settings = F.Settings(atol=1e9, rtol=1e-10, final_time=YEAR)  # run for one year, strict accuracy
    model.settings.stepsize = F.Stepsize(initial_value=10, growth_factor=1.1, cutback_factor=0.6,  # start at 10 s
        target_nb_iterations=6, max_stepsize=2 * DAY)  # grow to at most 2 days per step
    model.initialise()                               # get ready
    model.run()                                      # run it
    atoms = sum(s.data[-1] for s in totals) * metal  # all hydrogen per square meter, counting only the metal part
    return atoms * AREA * 0.5 / 6.022e23 * 3.016     # half the fuel is tritium: turn atoms into grams

# ---------- run everything ----------
NAMES = ["bulk", "nanoporous, vacancies only", "nanoporous + pore walls"]  # the three walls
COLORS = ["#257de0", "#f47230", "#00b894"]           # one color each
rows = []                                            # empty table
fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)  # two plots side by side
for ax, (case, counts) in zip(axes, KMC.items()):    # each KMC assumption
    print(f"\n{case}: grams of tritium after 1 year")  # header
    print(f"{'Temp':>7}{'Bulk':>10}{'Nano':>10}{'Nano+walls':>13}")  # column names
    grams = []                                       # results for this plot
    for i, temp in enumerate(TEMPS):                 # each temperature
        bulk = NATURAL + [(counts["bulk"][i] / 1e6, VACANCY_EV)]  # traps in bulk
        nano = NATURAL + [(counts["nano"][i] / 1e6, VACANCY_EV)]  # traps in nanoporous
        g = [run_wall(temp, bulk, METAL["bulk"]),    # run bulk
             run_wall(temp, nano, METAL["nano"]),    # run nanoporous with vacancies only
             run_wall(temp, nano + [PORE_WALLS], METAL["nano"])]  # run nanoporous with sticky pore walls too
        grams.append(g)                              # save for the plot
        rows.append([case, temp] + [f"{v:.4g}" for v in g])  # save for the table
        print(f"{temp:>5} K{g[0]:>10.3f}{g[1]:>10.3f}{g[2]:>13.3f}", flush=True)  # one row
    for name, color, line in zip(NAMES, COLORS, np.array(grams).T):  # draw each wall
        ax.plot(TEMPS, line, color=color, lw=2, marker="o", ms=6, label=name)  # its line
    ax.set_yscale("log")                             # each step up is 10x more
    ax.set_xlabel("Wall temperature (K)")            # bottom label
    ax.set_title(f"If {case}")                       # title
    ax.spines[["top", "right"]].set_visible(False)   # remove extra border lines
    ax.grid(axis="y", color="#e1e0d9", lw=0.8)       # light guide lines
    ax.set_axisbelow(True)                           # keep them behind the data
axes[0].set_ylabel("Tritium in the wall after 1 year (grams)")  # side label
axes[0].legend(frameon=False, loc="lower left")      # legend
fig.tight_layout()                                   # stop labels from overlapping
fig.savefig("bulk_vs_nanoporous.png", dpi=150)       # save the picture
with open("bulk_vs_nanoporous.csv", "w", newline="") as f:  # save the table
    csv.writer(f).writerows([["kmc_case", "temp_K"] + NAMES] + rows)  # column names, then the rows
print("\nSaved bulk_vs_nanoporous.png and bulk_vs_nanoporous.csv")  # done
