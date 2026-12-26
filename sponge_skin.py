# Can a thin nanoporous skin on solid tungsten keep tritium low? Tests skins from 0.01 mm to the full 1 cm wall.
# Low estimate: fuel only soaks in through the metal from the front.
# High estimate: fuel gas also spreads through the open pores, so the whole skin fills like its front surface.
import warnings                                      # lets us hide messages we don't need
warnings.filterwarnings("ignore")                    # hide them
import csv                                           # for saving a table
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings ----------
WALL = 0.01                                          # total wall thickness in meters (1 cm)
AREA = 63                                            # wall area in square meters
W_ATOMS = 6.3e28                                     # tungsten atoms in one cubic meter of solid metal
PLASMA = 1e21                                        # fuel atoms hitting each square meter per second
STOP_DEPTH = 4.5e-9                                  # how deep they land in meters
DAY = 86400                                          # seconds in a day
YEAR = 365 * DAY                                     # seconds in a year
KB = 8.617e-5                                        # turns temperature into energy (eV per kelvin)
SLOW = 1e-3                                          # slows falling in AND escaping by 1000x so the solver keeps up
FALL_IN = 4.1e-7 / (1.1e-10**2 * 6 * W_ATOMS)        # how fast hydrogen falls into a trap
METAL = 0.41                                         # the skin is 41% metal, the rest is empty space
STRAND = 50                                          # strand thickness in nanometers
WALL_SPOTS = (0.070 * 10 / STRAND, 1.40)             # pore wall spots: 14,000 per million atoms, 1.40 eV to leave
NATURAL = [(1.3e-3, 0.87), (4.0e-4, 1.00)]           # traps already in tungsten (share of atoms, eV to escape)
VACANCIES = {600: 1253, 850: 820, 1000: 300}         # your KMC bulk counts per million atoms at each temperature
SKINS = [0.01, 0.1, 1, 10]                           # skin thickness in millimeters (10 = the whole wall is sponge)
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this

def to_grams(atoms):                                 # turns hydrogen per square meter into grams of tritium
    return atoms * AREA * 0.5 / 6.022e23 * 3.016     # half the fuel is tritium

def run_wall(temp, skin_mm):                         # runs one wall for one year, returns grams of tritium
    skin = skin_mm / 1000                            # skin thickness in meters
    speed = 4.1e-7 * np.exp(-0.39 / (KB * temp))     # how fast hydrogen moves at this temperature
    surface = PLASMA * STOP_DEPTH / speed            # moving hydrogen just under the surface
    points = np.concatenate([[0], np.geomspace(1e-9, 1e-5, 150), np.geomspace(1e-5, WALL, 600)])  # depths to track
    if 0 < skin < WALL:                              # if there is both a skin and solid metal
        points = np.concatenate([points, skin + np.geomspace(1e-9, WALL - skin, 300)[:-1], [skin]])  # extra points where they meet
    points = np.unique(np.round(points, 12))         # sort them and remove repeats
    model = F.HydrogenTransportProblem()             # start an empty simulation
    model.show_progress_bar = False                  # keep the screen clean
    model.mesh = F.Mesh1D(points)                    # give it the depths
    solid = F.Material(D_0=4.1e-7, E_D=0.39)         # how hydrogen moves in solid tungsten
    sponge = F.Material(D_0=METAL * 4.1e-7, E_D=0.39)  # only 41% as much metal to move through
    natural_and_vacancies = NATURAL + [(VACANCIES[temp] / 1e6, 1.43)]  # traps found in both layers
    layers = []                                      # list of layers: (region, how much is metal, its traps)
    if skin > 0:                                     # the sponge layer in front
        layers.append((F.VolumeSubdomain1D(id=1, borders=[0, skin], material=sponge), METAL, natural_and_vacancies + [WALL_SPOTS]))
    if skin < WALL:                                  # the solid layer behind it
        layers.append((F.VolumeSubdomain1D(id=2, borders=[skin, WALL], material=solid), 1.0, natural_and_vacancies))
    front = F.SurfaceSubdomain1D(id=3, x=0)          # side facing the plasma
    back = F.SurfaceSubdomain1D(id=4, x=WALL)        # side touching the steel
    model.subdomains = [region for region, _, _ in layers] + [front, back]  # add everything
    H = F.Species("H")                               # hydrogen that is free to move
    model.species = [H]                              # add it
    model.reactions, model.exports = [], []          # empty lists for trapping rules and totals
    for n, (region, metal, traps) in enumerate(layers):  # each layer
        model.exports.append(F.TotalVolume(field=H, volume=region))  # count moving hydrogen in this layer
        for i, (share, energy) in enumerate(traps):  # each trap in this layer
            stuck = F.Species(f"stuck_{n}_{i}", mobile=False)  # hydrogen stuck in this trap
            empty = F.ImplicitSpecies(n=metal * share * W_ATOMS, others=[stuck])  # empty = all minus filled
            model.species.append(stuck)              # add it
            model.reactions.append(Rule(reactant=[H, empty], product=[stuck],  # free hydrogen + empty trap = stuck
                k_0=SLOW * FALL_IN, E_k=0.39, p_0=SLOW * 1e13, E_p=energy, volume=region))  # falling in and escaping
            model.exports.append(F.TotalVolume(field=stuck, volume=region))  # count stuck hydrogen
    model.boundary_conditions = [                    # what happens at the two sides
        F.FixedConcentrationBC(subdomain=front, value=surface, species=H),  # plasma keeps the front loaded
        F.FixedConcentrationBC(subdomain=back, value=0, species=H)]  # anything reaching the back leaves
    model.temperature = temp                         # same temperature all the way through
    model.settings = F.Settings(atol=1e9, rtol=1e-10, final_time=YEAR)  # run for one year, strict accuracy
    model.settings.stepsize = F.Stepsize(initial_value=10, growth_factor=1.1, cutback_factor=0.6,  # start at 10 s
        target_nb_iterations=6, max_stepsize=2 * DAY)  # grow to at most 2 days per step
    model.initialise()                               # get ready
    model.run()                                      # run it
    return to_grams(sum(total.data[-1] for total in model.exports))  # add up all the hydrogen

def full_skin(temp, skin_mm):                        # tritium if the whole skin fills up like its front surface
    falling = PLASMA * STOP_DEPTH / 4.1e-7 * FALL_IN  # how fast empty traps get filled (temperature cancels out)
    stuck = 0                                        # start counting
    for share, energy in NATURAL + [(VACANCIES[temp] / 1e6, 1.43), WALL_SPOTS]:  # each trap in the skin
        escaping = 1e13 * np.exp(-energy / (KB * temp))  # how fast hydrogen gets out
        stuck += share * falling / (falling + escaping)  # share of this trap that stays full
    return to_grams(stuck * W_ATOMS * METAL * skin_mm / 1000)  # turn into grams

# ---------- run everything ----------
COLORS = {600: "#84b9f3", 850: "#257de0", 1000: "#0f4a96"}  # light = cooler, dark = hotter
rows = []                                            # empty table
fig, ax = plt.subplots(figsize=(8, 5))               # make a blank plot
for temp in VACANCIES:                               # each temperature
    solid_wall = run_wall(temp, 0)                   # solid tungsten, no skin
    print(f"\n{temp} K, solid wall: {solid_wall:.3f} g")  # header
    low, high = [], []                               # empty lists for this temperature
    for skin in SKINS:                               # each skin thickness
        low.append(run_wall(temp, skin))             # fuel only soaks in from the front
        behind = solid_wall if skin < 10 else 0      # solid metal behind the skin fills like a normal wall
        high.append(max(low[-1], full_skin(temp, skin) + behind))  # skin full, plus the solid behind it
        rows.append([temp, skin, f"{solid_wall:.4g}", f"{low[-1]:.4g}", f"{high[-1]:.4g}"])  # save for the table
        print(f"  {skin:>5} mm skin: {low[-1]:.3f} to {high[-1]:.3f} g", flush=True)  # one row
    ax.fill_between(SKINS, low, high, color=COLORS[temp], alpha=0.25, lw=0)  # low to high estimate
    ax.plot(SKINS, low, color=COLORS[temp], lw=2, marker="o", ms=6, label=f"{temp} K skin")  # low estimate
    ax.axhline(solid_wall, color=COLORS[temp], lw=1.5, ls="--")  # solid wall for comparison
ax.plot([], [], color="#666666", lw=1.5, ls="--", label="solid wall, no skin")  # legend entry for the dashed lines
ax.set_xscale("log")                                 # spread the thicknesses out evenly
ax.set_yscale("log")                                 # each step up is 10x more
ax.set_xticks(SKINS, ["0.01", "0.1", "1", "10\n(all sponge)"])  # show the real thicknesses
ax.set_yticks([0.01, 0.1, 1, 10, 100, 1000], ["0.01", "0.1", "1", "10", "100", "1,000"])  # plain numbers
ax.minorticks_off()                                  # remove extra tick marks
ax.set_xlabel("Skin thickness (mm)")                 # bottom label
ax.set_ylabel("Tritium in the wall after 1 year (grams)")  # side label
ax.set_title(f"Nanoporous skin on solid tungsten, {STRAND} nm strands\nLine = fuel soaks in from the front, shading = gas also fills the pores", fontsize=11)  # title
ax.spines[["top", "right"]].set_visible(False)       # remove extra border lines
ax.grid(axis="y", color="#e1e0d9", lw=0.8)           # light guide lines
ax.set_axisbelow(True)                               # keep them behind the data
ax.legend(frameon=False, loc="upper left")           # show the legend
fig.savefig("sponge_skin.png", dpi=150, bbox_inches="tight")  # save the picture
with open("sponge_skin.csv", "w", newline="") as f:  # save the table
    csv.writer(f).writerows([["temp_K", "skin_mm", "solid_wall_g", "low_g", "high_g"]] + rows)  # column names, then rows
print("\nSaved sponge_skin.png and sponge_skin.csv")  # done
