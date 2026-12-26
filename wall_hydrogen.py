# How much fuel gets stuck in a 1 cm tungsten wall after one year of nonstop plasma?
# Compares a fresh wall with a neutron-damaged wall at 600, 800 and 1000 K.
import warnings                                      # lets us hide messages we don't need
warnings.filterwarnings("ignore")                    # hide them
import csv                                           # for saving a table
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings ----------
WALL = 0.01                                          # wall thickness in meters (1 cm, same as your tokamak armor)
AREA = 63                                            # wall area of your SPARC-size model in square meters
W_ATOMS = 6.3e28                                     # tungsten atoms in one cubic meter
PLASMA = 1e21                                        # fuel atoms hitting each square meter per second
STOP_DEPTH = 4.5e-9                                  # how deep they land in meters (same as the lab test)
DAY = 86400                                          # seconds in a day
YEAR = 365 * DAY                                     # seconds in a year
TEMPS = [600, 800, 1000]                             # wall temperatures in kelvin
KB = 8.617e-5                                        # turns temperature into energy (eV per kelvin)
SLOW = 1e-3                                          # slows falling in AND escaping by 1000x so the solver can keep up
NATURAL = [(1.3e-3, 0.87), (4.0e-4, 1.00)]           # traps 1 and 2 from the lab test (share of atoms, eV to escape)
VACANCY = [(2.0e-3, 1.43)]                           # neutron damage: 2,000 per million atoms, 1.43 eV to escape
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this

def run_wall(temp, damaged):                         # runs one wall for one year
    speed = 4.1e-7 * np.exp(-0.39 / (KB * temp))     # how fast hydrogen moves at this temperature
    surface = PLASMA * STOP_DEPTH / speed            # moving hydrogen just under the surface: what lands = what leaks out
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
    for i, (share, energy) in enumerate(NATURAL + (VACANCY if damaged else [])):  # damage adds the vacancy trap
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
    depths = [F.Profile1DExport(field=s) for s in model.species]  # record how deep it goes
    model.exports = totals + depths                  # record all of these
    model.settings = F.Settings(atol=1e9, rtol=1e-10, final_time=YEAR)  # run for one year, strict accuracy
    model.settings.stepsize = F.Stepsize(initial_value=10, growth_factor=1.1, cutback_factor=0.6,  # start at 10 s
        target_nb_iterations=6, max_stepsize=2 * DAY)  # grow to at most 2 days per step
    model.initialise()                               # get ready
    model.run()                                      # run it
    days = np.array(totals[0].t) / DAY               # times in days
    amount = sum(np.array(s.data) for s in totals)   # all hydrogen in the wall per square meter
    grams = amount * AREA * 0.5 / 6.022e23 * 3.016   # half the fuel is tritium: turn atoms into grams
    x_mm = np.array(depths[0].x) * 1000              # depths in millimeters
    per_million = sum(np.array(d.data[-1]) for d in depths) / W_ATOMS * 1e6  # hydrogen per million tungsten atoms
    order = np.argsort(x_mm)                         # put the depths in order
    x_mm, per_million = x_mm[order], per_million[order]  # sort both lists the same way
    filled = 100 * np.array(depths[-1].data[-1])[order][0] / (VACANCY[0][0] * W_ATOMS) if damaged else None  # % of vacancies filled
    half = np.interp(-per_million[0] / 2, -per_million, x_mm)  # depth where it drops to half
    return days, grams, x_mm, per_million, filled, half  # hand back the results

# ---------- run all six walls ----------
results = {}                                         # empty place for the results
print(f"{'Wall':<10}{'Temp':>6}{'Tritium after 1 year':>23}{'Vacancies filled':>18}{'Half depth':>12}")  # table header
for damaged in (False, True):                        # fresh wall, then damaged wall
    for temp in TEMPS:                               # each temperature
        r = results[damaged, temp] = run_wall(temp, damaged)  # run it and save the result
        filled = f"{r[4]:.1f}%" if damaged else "-"  # share of vacancies near the plasma that hold hydrogen
        print(f"{'damaged' if damaged else 'fresh':<10}{temp:>4} K{r[1][-1]:>20.3f} g{filled:>18}{r[5]:>9.1f} mm", flush=True)  # one row

with open("wall_hydrogen.csv", "w", newline="") as f:  # save the table
    out = csv.writer(f)                              # table writer
    out.writerow(["damaged", "temp_K", "tritium_g_1yr", "vacancies_filled_pct", "half_depth_mm"])  # column names
    for (damaged, temp), r in results.items():       # each result
        out.writerow([damaged, temp, f"{r[1][-1]:.4g}", "" if r[4] is None else f"{r[4]:.4g}", f"{r[5]:.3g}"])  # one row

# ---------- plot ----------
colors = {600: "#84b9f3", 800: "#257de0", 1000: "#0f4a96"}  # light = cooler, dark = hotter
fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5))  # two plots side by side
for (damaged, temp), r in results.items():           # each wall
    left.plot(r[0], r[1], color=colors[temp], lw=2, ls="-" if damaged else "--",  # solid = damaged, dashed = fresh
              label=f"{temp} K, {'damaged' if damaged else 'fresh'}")  # its name
    if damaged:                                      # only the damaged walls go on the right plot
        right.plot(r[2], r[3], color=colors[temp], lw=2, label=f"{temp} K")  # hydrogen vs depth
left.set_yscale("log")                               # each step up is 10x more
left.set_ylim(1e-3, 100)                             # range in grams
left.set_xlim(0, 365)                                # one year
left.set_xlabel("Days of nonstop plasma")            # bottom label
left.set_ylabel("Tritium stuck in the wall (grams)") # side label
left.set_title("How much gets stuck")                # title
right.set_yscale("log")                              # each step up is 10x more
right.set_ylim(0.1, 5000)                            # range
right.set_xlim(0, 10)                                # the full 1 cm wall
right.set_xlabel("Depth from the plasma side (mm)")  # bottom label
right.set_ylabel("Hydrogen per million tungsten atoms")  # side label
right.set_title("How deep it goes in the damaged wall")  # title
for ax in (left, right):                             # tidy up both plots
    ax.spines[["top", "right"]].set_visible(False)   # remove extra border lines
    ax.grid(axis="y", color="#e1e0d9", lw=0.8)       # light guide lines
    ax.set_axisbelow(True)                           # keep them behind the data
left.legend(frameon=False, ncol=2, loc="lower right", fontsize=9)  # legend
right.legend(frameon=False)                          # legend
fig.tight_layout()                                   # stop labels from overlapping
fig.savefig("wall_hydrogen.png", dpi=150)            # save the picture
print("Saved wall_hydrogen.png and wall_hydrogen.csv")  # done
