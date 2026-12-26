# Does helium from the plasma get out of the tungsten, or get stuck in a vacancy?
# Drops helium atoms just under a surface, lets them wander, and counts how many escape.
# Vacancy counts come from the KMC in tungsten-radiation-damage (0.015 dpa).
import csv                                           # for saving a table
import numpy as np                                   # number and array tools
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings ----------
CELL = 0.3165                                        # size of one tungsten cell in nanometers (2 atoms each)
DEPTH = 1.7  # how deep helium lands in nanometers (SRIM: 100 eV, average 17 A)
HELIUM = 4000                                        # helium atoms to follow for each case
BOX = 128                                            # vacancies are placed in a repeating box this many cells wide
TEMPS = [600, 700, 750, 800, 850, 900, 950, 1000]    # temperatures in kelvin
KMC = {                                              # your KMC vacancies per million atoms
    "vacancies move alone": {                        # vacancies don't stick to each other
        "solid": [1253, 1099, 987, 836, 820, 666, 502, 300],  # solid tungsten
        "nano": [13019, 5503, 1027, 145, 7, 0, 0, 0]},  # 10 nm strands
    "vacancies form clusters": {                     # vacancies stick together
        "solid": [1294, 1179, 1121, 1217, 1278, 1373, 1248, 722],  # solid tungsten
        "nano": [12985, 12240, 10649, 11455, 8946, 5405, 1560, 220]}}  # 10 nm strands
rng = np.random.default_rng(1)                       # random numbers (same every run)
MOVES = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])  # the 6 directions to hop

def escape_percent(vacancies, strand):               # strand = thickness in nm, or None for a flat solid wall
    empty = rng.random((BOX, BOX, BOX)) < 2 * vacancies / 1e6  # put vacancies in random cells
    sticky = empty.copy()                            # cells where helium gets caught
    for axis in range(3):                            # in each direction
        for side in (1, -1):                         # on both sides
            sticky |= np.roll(empty, side, axis)     # helium also gets caught right next to a vacancy
    along = rng.random((HELIUM, 2)) * BOX            # random starting spots along the surface
    if strand is None:                               # flat solid wall
        spot = np.column_stack([np.full(HELIUM, DEPTH / CELL), along])  # start at the chosen depth
    else:                                            # round strand
        radius = strand / 2 / CELL                   # strand radius in cells
        angle = rng.random(HELIUM) * 2 * np.pi       # random spot around the strand
        from_center = radius - DEPTH / CELL          # start at the chosen depth under its surface
        spot = np.column_stack([from_center * np.cos(angle), from_center * np.sin(angle), along[:, 0]])  # starting spots
    spot = np.round(spot).astype(int)                # snap to whole cells
    shift = rng.integers(0, BOX, (HELIUM, 3))        # give each helium its own random patch of vacancies
    escaped = 0                                      # nobody has escaped yet
    while len(spot):                                 # keep going until every helium is out or stuck
        if strand is None:                           # flat wall
            out = spot[:, 0] < 0                     # it crossed the surface
        else:                                        # strand
            out = spot[:, 0]**2 + spot[:, 1]**2 > radius**2  # it left the strand
        x, y, z = ((spot + shift) % BOX).T           # which cell of the box each helium is in
        stuck = sticky[x, y, z] & ~out               # caught by a vacancy
        escaped += out.sum()                         # count the ones that got out
        still_going = ~(out | stuck)                 # the rest keep moving
        spot, shift = spot[still_going], shift[still_going]  # drop the finished ones
        spot = spot + MOVES[rng.integers(0, 6, len(spot))]  # everyone left hops one cell
    return 100 * escaped / HELIUM                    # percent that escaped

# ---------- run everything ----------
rows = []                                            # empty table
fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)  # two plots side by side
for ax, (case, counts) in zip(axes, KMC.items()):    # each KMC assumption
    print(f"\n{case}: percent of helium that escapes")  # header
    print(f"{'Temp':>7}{'Solid':>8}{'10 nm':>8}{'50 nm (range)':>16}")  # column names
    solid, thin, low, high = [], [], [], []          # empty lists for this plot
    for temp, n_solid, n_nano in zip(TEMPS, counts["solid"], counts["nano"]):  # each temperature
        solid.append(escape_percent(n_solid, None))  # flat solid wall
        thin.append(escape_percent(n_nano, 10))      # 10 nm strands
        pair = [escape_percent(n_solid, 50), escape_percent(n_nano, 50)]  # 50 nm with solid or 10 nm vacancy counts
        low.append(min(pair))                        # worse of the two
        high.append(max(pair))                       # better of the two
        rows.append([case, temp, solid[-1], thin[-1], low[-1], high[-1]])  # save for the table
        print(f"{temp:>5} K{solid[-1]:>7.0f}%{thin[-1]:>7.0f}%{low[-1]:>9.0f} to {high[-1]:.0f}%", flush=True)  # one row
    ax.fill_between(TEMPS, low, high, color="#00b894", alpha=0.2, lw=0, label="50 nm strands (possible range)")  # unknown range
    ax.plot(TEMPS, solid, color="#257de0", lw=2, marker="o", ms=6, label="solid wall")  # solid
    ax.plot(TEMPS, thin, color="#f47230", lw=2, marker="o", ms=6, label="10 nm strands")  # thin strands
    ax.set_xlabel("Temperature (K)")                 # bottom label
    ax.set_title(f"If {case}")                       # title
    ax.set_ylim(0, 103)                              # 0 to 100 percent
    ax.spines[["top", "right"]].set_visible(False)   # remove extra border lines
    ax.grid(axis="y", color="#e1e0d9", lw=0.8)       # light guide lines
    ax.set_axisbelow(True)                           # keep them behind the data
axes[0].set_ylabel("Helium that escapes (%)")        # side label
axes[1].legend(frameon=False, loc="upper left")      # legend
fig.tight_layout()                                   # stop labels from overlapping
fig.savefig("helium_escape.png", dpi=150)            # save the picture
with open("helium_escape.csv", "w", newline="") as f:  # save the table
    csv.writer(f).writerows([["kmc_case", "temp_K", "solid_pct", "nano10_pct", "nano50_low_pct", "nano50_high_pct"]] + rows)  # names, then rows
print("\nSaved helium_escape.png and helium_escape.csv")  # done
