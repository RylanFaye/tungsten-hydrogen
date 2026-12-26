# Copies a real experiment: shoot deuterium into tungsten, then heat it and watch the deuterium come out.
# Experiment: Ogorodnikova et al. 2003. Settings: FESTIM validation report (github.com/festim-dev/V-V-report).
import festim as F                                   # the hydrogen simulator
import numpy as np                                   # number and array tools
import ufl                                           # lets us write formulas FESTIM understands
import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save plots to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands

# ---------- settings ----------
THICKNESS = 5e-4                                     # foil thickness in meters (0.5 mm)
W_ATOMS = 6.3e28                                     # tungsten atoms in one cubic meter
BEAM = 2.5e19                                        # deuterium atoms hitting each square meter per second
BEAM_TIME = 400                                      # seconds the beam is on
HEAT_START = BEAM_TIME + 50                          # heating starts after a 50 second rest
T_START = 293                                        # starting temperature in kelvin (room temperature)
T_END = 750                                          # temperature where we stop heating
HEAT_RATE = 8                                        # kelvin added every second while heating

# ---------- the foil ----------
points = np.unique(np.concatenate([                  # list of depths where we track deuterium
    np.linspace(0, 30e-9, 200),                      # very close together near the surface, where the beam lands
    np.linspace(30e-9, 3e-6, 300),                   # a bit more spread out below that
    np.linspace(3e-6, 20e-6, 200),                   # more spread out again
    np.linspace(20e-6, THICKNESS, 100),              # far apart deep in the foil, where little happens
]))                                                  # np.unique removes repeated points
model = F.HydrogenTransportProblem()                 # start an empty simulation
model.mesh = F.Mesh1D(points)                        # give it our list of depths
tungsten = F.Material(D_0=4.1e-7, E_D=0.39)          # how fast deuterium moves in tungsten (0.39 eV to hop)
foil = F.VolumeSubdomain1D(id=1, borders=[0, THICKNESS], material=tungsten)  # the foil is all tungsten
front = F.SurfaceSubdomain1D(id=1, x=0)              # the side the beam hits
back = F.SurfaceSubdomain1D(id=2, x=THICKNESS)       # the far side
model.subdomains = [foil, front, back]               # add all three to the simulation

# ---------- the beam ----------
def landing_spot(x):                                 # where the beam's atoms stop inside the metal
    return ufl.exp(-0.5 * ((x[0] - 4.5e-9) / 2.5e-9) ** 2) / (2.5e-9 * (2 * np.pi) ** 0.5)  # bell curve 4.5 nm deep

def beam_source(x, t):                               # deuterium added at each depth and time
    return ufl.conditional(t <= BEAM_TIME, BEAM, 0) * landing_spot(x)  # beam on for 400 s, then off

# ---------- traps the beam creates ----------
def beam_made_traps(x, t):                           # trap 3 builds up while the beam is on
    near = 6e-4 * landing_spot(x)                    # traps made right where the atoms stop
    deeper = 2e-4 * ufl.conditional(x[0] < 1e-6, 1e6, 0)  # traps made in the first 0.001 mm
    making = BEAM * (near + deeper)                  # new traps per second
    filling_up = BEAM * (near / (0.1 * W_ATOMS) + deeper / (0.01 * W_ATOMS))  # slows down as damage piles up
    beam_seconds = ufl.conditional(t <= BEAM_TIME, t, BEAM_TIME)  # stop making traps when the beam stops
    return ufl.conditional(filling_up > 1e-30,       # only where the beam actually makes traps
                           making / (filling_up + 1e-30) * (1 - ufl.exp(-filling_up * beam_seconds)), 0)  # traps so far

# ---------- three kinds of traps ----------
D = F.Species("D")                                   # deuterium that is free to move
model.species = [D]                                  # add it to the simulation
model.reactions = []                                 # empty list for the trapping rules
Rule = getattr(F, "ArrheniusReaction", None) or F.Reaction  # newer FESTIM versions renamed this
trapped = []                                         # empty list for the stuck deuterium
traps = [                                            # each trap: (how many there are, energy in eV to escape)
    (1.3e-3 * W_ATOMS, 0.87),                        # trap 1: 1,300 per million atoms, weak
    (4.0e-4 * W_ATOMS, 1.00),                        # trap 2: 400 per million atoms, medium
    (beam_made_traps, 1.50),                         # trap 3: made by the beam, strong
]                                                    # end of the trap list
for i, (amount, escape_energy) in enumerate(traps, start=1):  # set up the traps one at a time
    stuck = F.Species(f"stuck_{i}", mobile=False)    # deuterium stuck in this trap can't move
    empty = F.ImplicitSpecies(n=amount, others=[stuck])  # empty traps = all traps minus filled ones
    model.species.append(stuck)                      # add the stuck deuterium to the simulation
    trapped.append(stuck)                            # remember it for the plot
    model.reactions.append(Rule(                     # the rule for getting stuck and escaping
        reactant=[D, empty], product=[stuck],        # free deuterium + empty trap = stuck deuterium
        k_0=4.1e-7 / (1.1e-10**2 * 6 * W_ATOMS), E_k=0.39,  # how fast it falls in
        p_0=1e13, E_p=escape_energy,                 # 10 trillion escape tries per second
        volume=foil))                                # this happens everywhere in the foil

# ---------- conditions ----------
model.sources = [F.ParticleSource(value=beam_source, volume=foil, species=D)]  # turn on the beam
model.boundary_conditions = [                        # what happens at the two surfaces
    F.FixedConcentrationBC(subdomain=front, value=0, species=D),  # deuterium reaching the front leaves
    F.FixedConcentrationBC(subdomain=back, value=0, species=D)]   # deuterium reaching the back leaves

def temperature(t):                                  # temperature at each moment
    return float(T_START + HEAT_RATE * max(0, t - HEAT_START))  # room temperature, then a steady climb

model.temperature = temperature                      # give it to the simulation

# ---------- what to record ----------
out_front = F.SurfaceFlux(field=D, surface=front)    # deuterium leaving the front each second
out_back = F.SurfaceFlux(field=D, surface=back)      # deuterium leaving the back each second
totals = [F.TotalVolume(field=s, volume=foil) for s in trapped]  # total stuck in each trap
model.exports = [out_front, out_back] + totals       # record all of these

# ---------- run ----------
model.settings = F.Settings(atol=1e10, rtol=1e-10,   # how exact each step has to be
                            final_time=HEAT_START + (T_END - T_START) / HEAT_RATE)  # stop at 750 K
model.settings.stepsize = F.Stepsize(                # how big each time step is
    initial_value=0.5, growth_factor=1.1, cutback_factor=0.9, target_nb_iterations=4,  # start at 0.5 s and adjust
    max_stepsize=lambda t: 0.5 if t >= HEAT_START else None,  # small steps while heating
    milestones=[BEAM_TIME, HEAT_START])              # land exactly on beam off and heat on
model.initialise()                                   # get everything ready
model.run()                                          # run it

# ---------- results ----------
t = np.array(out_front.t)                            # all the times
temp = T_START + HEAT_RATE * (t - HEAT_START)        # turn time into temperature
release = np.array(out_front.data) + np.array(out_back.data)  # total leaving from both sides
per_trap = [-np.diff(np.array(s.data)) / np.diff(t) for s in totals]  # how fast each trap empties
lab_T, lab_release = np.genfromtxt("ogorodnikova-original.csv", delimiter=",").T  # the real lab data
hot = t >= HEAT_START                                # only look at the heating part
sim_at_lab = np.interp(lab_T, temp[hot], release[hot])  # simulation at the lab's temperatures
sim_total = np.trapezoid(sim_at_lab, lab_T) / HEAT_RATE  # total deuterium released in the simulation
lab_total = np.trapezoid(lab_release, lab_T) / HEAT_RATE  # total deuterium released in the lab
start = np.argmax(hot)                               # the moment heating starts
stuck_now = np.array([s.data[start] for s in totals])  # how much is in each trap at that moment

print("\nDeuterium stuck when heating starts:")      # header
for i, amount in enumerate(stuck_now, start=1):      # go through the traps
    print(f"  trap {i}: {amount:.2e} per m2 ({100 * amount / stuck_now.sum():.0f}%)")  # amount and share
print(f"Of all the deuterium shot in, {100 * stuck_now.sum() / (BEAM * BEAM_TIME):.0f}% stayed")  # share kept
print(f"Hottest release, simulation: {temp[hot][np.argmax(release[hot])]:.0f} K")  # peak temperature in the simulation
print(f"Hottest release, lab:        {lab_T[np.argmax(lab_release)]:.0f} K")  # peak temperature in the lab
print(f"Total released, simulation:  {sim_total:.2e} per m2")  # total from the simulation
print(f"Total released, lab:         {lab_total:.2e} per m2")  # total from the lab
print(f"Difference: {100 * (sim_total - lab_total) / lab_total:+.0f}%")  # how far off we are

# ---------- plot ----------
fig, ax = plt.subplots(figsize=(8, 5))               # make a blank plot
colors = ["#257de0", "#f47230", "#00b894"]           # one color per trap
for i, (r, c) in enumerate(zip(per_trap, colors), start=1):  # go through the traps
    show = hot[1:]                                   # only the heating part
    ax.fill_between(temp[1:][show], 0, r[show] / 1e18, color=c, alpha=0.2, lw=0)  # shaded area for this trap
    ax.plot(temp[1:][show], r[show] / 1e18, color=c, lw=1.5, label=f"Trap {i} ({traps[i-1][1]:.2f} eV)")  # its outline
ax.plot(temp[hot], release[hot] / 1e18, color="#0b0b0b", lw=2.5, label="Simulation total")  # the full simulation
ax.scatter(lab_T, lab_release / 1e18, s=28, color="white", edgecolor="#0b0b0b", zorder=5, label="Lab experiment")  # real data
ax.set_xlim(T_START, T_END)                          # temperature range
ax.axhline(0, color="#666666", lw=1)                 # line at zero: below it, a trap is filling up
ax.set_xlabel("Temperature (K)")                     # bottom label
ax.set_ylabel("Deuterium leaving (10$^{18}$ per m$^2$ per second)")  # side label
ax.set_title("Heating deuterium out of tungsten")    # title
ax.spines[["top", "right"]].set_visible(False)       # remove extra border lines
ax.grid(axis="y", color="#e1e0d9", lw=0.8)           # light guide lines
ax.set_axisbelow(True)                               # keep guide lines behind the data
ax.legend(frameon=False)                             # show the legend
fig.savefig("tungsten_tds.png", dpi=150, bbox_inches="tight")  # save the picture
print("Saved tungsten_tds.png")                      # done
