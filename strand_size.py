# Can thicker strands save nanoporous tungsten? Compares tritium in sponges with 10 to 1000 nm strands to bulk.
# We don't have vacancy counts for thicker strands yet, so each size is run twice:
# best case = no vacancies at all, worst case = as many vacancies as bulk.
import warnings                                      # lets us hide messages we don't need
warnings.filterwarnings("ignore")                    # hide them
import csv                                           # for saving a table
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings (same as bulk_vs_nanoporous.py) ----------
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
WALL_EV = 1.40                                       # energy to leave a pore wall
METAL = 0.41                                         # the sponge is 41% metal, the rest is empty space
SIZES = [10, 20, 50, 100, 200, 500, 1000]            # strand thickness in nanometers
BULK_VACANCIES = {750: 987, 850: 820, 1000: 300}     # your KMC bulk counts per million atoms at each temperature
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this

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
COLORS = {750: "#84b9f3", 850: "#257de0", 1000: "#0f4a96"}  # light = cooler, dark = hotter
rows = []                                            # empty table
fig, ax = plt.subplots(figsize=(8, 5))               # make a blank plot
for temp, count in BULK_VACANCIES.items():           # each temperature
    vacancies = [(count / 1e6, VACANCY_EV)]          # vacancy traps, same amount as bulk
    bulk = run_wall(temp, NATURAL + vacancies, 1.0)  # solid tungsten
    print(f"\n{temp} K, bulk holds {bulk:.3f} g")    # header
    best, worst = [], []                             # empty lists for this temperature
    for size in SIZES:                               # each strand thickness
        spots = [(0.070 * 10 / size, WALL_EV)]       # wall spots: 70,000 per million at 10 nm, half at 20 nm, and so on
        best.append(run_wall(temp, NATURAL + spots, METAL))  # no vacancies
        worst.append(run_wall(temp, NATURAL + spots + vacancies, METAL))  # as many vacancies as bulk
        rows.append([temp, size, f"{bulk:.4g}", f"{best[-1]:.4g}", f"{worst[-1]:.4g}"])  # save for the table
        print(f"  {size:>5} nm strands: {best[-1]:.3f} to {worst[-1]:.3f} g", flush=True)  # one row
    ax.fill_between(SIZES, np.array(best) / bulk, np.array(worst) / bulk, color=COLORS[temp], alpha=0.25, lw=0)  # best to worst
    ax.plot(SIZES, np.array(best) / bulk, color=COLORS[temp], lw=2, marker="o", ms=6, label=f"{temp} K")  # best case line
ax.axhline(1, color="#191919", lw=1.5, ls="--")      # the line where sponge and bulk tie
ax.text(10, 0.9, "Below this line, the sponge wins", va="top", fontsize=9, color="#191919")  # label it
ax.set_xscale("log")                                 # spread the sizes out evenly
ax.set_yscale("log")                                 # each step up is 10x more
ax.set_xticks(SIZES, [str(s) for s in SIZES])        # show the real sizes
ax.set_yticks([0.3, 1, 3, 10, 30], ["0.3x", "1x", "3x", "10x", "30x"])  # show plain numbers
ax.minorticks_off()                                  # remove extra tick marks
ax.set_xlabel("Strand thickness (nm)")               # bottom label
ax.set_ylabel("Tritium compared to bulk (times)")    # side label
ax.set_title("How thick do strands need to be?\nLine = no vacancies, shading = up to as many as bulk", fontsize=11)  # title
ax.spines[["top", "right"]].set_visible(False)       # remove extra border lines
ax.grid(axis="y", color="#e1e0d9", lw=0.8)           # light guide lines
ax.set_axisbelow(True)                               # keep them behind the data
ax.legend(frameon=False)                             # show the legend
fig.savefig("strand_size.png", dpi=150, bbox_inches="tight")  # save the picture
with open("strand_size.csv", "w", newline="") as f:  # save the table
    csv.writer(f).writerows([["temp_K", "strand_nm", "bulk_g", "best_g", "worst_g"]] + rows)  # column names, then rows
print("\nSaved strand_size.png and strand_size.csv")  # done
