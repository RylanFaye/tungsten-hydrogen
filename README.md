# Hydrogen trapping in neutron-damaged tungsten

How much fusion fuel gets stuck in a damaged tungsten wall? Built with FESTIM. Work in progress.

**Read sections 7 and 8 first:** they change the results in sections 2 to 6.

**Changed on December 29, 2026:** sections 7 and 8 use new void amounts for the strands. The tungsten study switched to a better force model and fixed a mistake in how hits were placed, so the high end for strands came down. Solid tungsten didn't change. Sections 3 and 6 still use the old vacancy counts (see the notes there).

## 1. Check against a real experiment
`tungsten_tds.py` repeats the FESTIM validation case for Ogorodnikova et al. (2003). Total deuterium released is within 5% of the lab data. The trap values were fitted to this experiment, so this checks the setup and is not a prediction.

![Lab check](tungsten_tds.png)

## 2. Fresh vs damaged wall
`wall_hydrogen.py` runs a 1 cm wall for one year of nonstop plasma at 600, 800 and 1000 K.

![Wall results](wall_hydrogen.png)

Assumptions: 2,000 vacancies per million atoms at every temperature, 1.43 eV to escape, 1e21 atoms per m2 per second, one temperature through the whole wall. Trapping and escape rates are both slowed 1000x so the solver converges, which keeps their balance the same.

## 3. Bulk vs nanoporous
`bulk_vs_nanoporous.py` uses the vacancy counts from my tungsten-radiation-damage KMC (0.015 dpa, 10 nm strands) at 600 to 1000 K.

![Bulk vs nanoporous](bulk_vs_nanoporous.png)

- Counting vacancies only, nanoporous holds less tritium than bulk above about 700 K (vacancies move alone) or 920 K (vacancies form clusters).
- Counting hydrogen stuck to the pore walls, nanoporous holds more at every temperature: 8.0 g vs 1.2 g at 850 K.
- The pore walls are only about 2% full at 850 K, but there are about 70,000 wall spots per million atoms and only 820 vacancies per million in bulk.

**These vacancy counts are out of date.** They come from the first version of the KMC. The [newer version](https://github.com/RylanFaye/tungsten-radiation-damage) says strands get cleaner than bulk at about 700 K (vacancies move alone) or 830 K (vacancies form clusters). The main point here doesn't depend on them: at 850 K or hotter, more of the tritium in the strands sits on the pore walls than in vacancies.

Limits: the pore wall energy is 1.40 eV (published calculations give 1.35 to 1.51 eV below full coverage, and nanoporous still holds more across that range). Fuel only enters from the front, so gas moving through open pores is not included. The KMC vacancies come from an ion-beam damage rate, much faster than a reactor, and the 600 to 700 K nanoporous counts are probably too high.

## 4. How thick do the strands need to be?
`strand_size.py` repeats the comparison for strands from 10 to 1000 nm.

![Strand thickness](strand_size.png)

Thicker strands have fewer wall spots, but a full nanoporous wall only matches bulk at roughly 80 to 100 nm (750 K), 220 to 400 nm (850 K) and 650 nm or more (1000 K). At 50 nm it still holds about 3 times more than bulk at 850 K.

## 5. A thin nanoporous skin on solid tungsten
`sponge_skin.py` puts a nanoporous layer (50 nm strands) on solid tungsten, 1 cm total.

![Nanoporous skin](sponge_skin.png)

| Skin | 850 K | 1000 K |
|---|---|---|
| none | 1.2 g | 0.025 g |
| 0.1 mm | 1.3 g | 0.03 g |
| 1 mm | 1.9 to 2.4 g | 0.08 to 0.09 g |
| 10 mm (all sponge) | 3.7 to 12 g | 0.3 to 0.7 g |

The low number has fuel entering only through the front. The high number assumes gas also fills the pores as full as the front surface. A skin of 0.1 to 1 mm at 850 K or hotter adds little tritium.

Why use a skin: it could let plasma helium escape before it forms bubbles. Experiments on nanochannel tungsten films found fuzz less than half as thick as on bulk (https://www.osti.gov/biblio/1440458). Section 6 is a first test of this. A skin does not protect the solid metal from neutrons, which damage the whole wall.

Limits: vacancy counts for 50 nm strands are assumed equal to bulk, the whole wall is one temperature, and wear, heat flow and strand thickening are not included.

## 6. Does plasma helium get out?
`helium_escape.py` drops helium atoms just under a surface and counts how many escape before a vacancy catches them. In SRIM, 100 eV helium stops 1.7 nm deep on average (`data/He_100eV_Ed90`).

![Helium escape](helium_escape.png)

| Helium that escapes | Solid wall | 10 nm strands |
|---|---|---|
| 850 K, vacancies move alone | 40% | 99% |
| 850 K, vacancies form clusters | 33% | 5% |
| 1000 K, vacancies move alone | 60% | 100% |
| 1000 K, vacancies form clusters | 42% | 82% |

Thin strands let more helium out only when they are hot enough to clear their vacancies. Below about 730 K (vacancies move alone) or 935 K (vacancies form clusters) they do worse than solid tungsten.

**These also use the old vacancy counts.** Fewer vacancies in hot strands would let more helium out, so the clusters rows for 10 nm strands are probably too low. I haven't rerun this one yet.

Limits: it follows one helium atom at a time, so it leaves out helium atoms sticking to each other and forming bubbles. The 50 nm strands are shown as a range because their vacancy count has not been simulated yet.

## 7. Voids change the answer
Sections 2 to 6 treat hot solid tungsten as nearly free of traps. Real neutron-irradiated tungsten fills with voids when it is hot, and [void_growth.py](https://github.com/RylanFaye/tungsten-radiation-damage) suggests thin strands mostly avoid them. `voids_tritium.py` adds voids to both.

![Tritium with voids](voids_tritium.png)

| Tritium after 1 year | 900 K | 1000 K | 1100 K | 1200 K |
|---|---|---|---|---|
| Solid, no voids | 0.003 g | 0.001 g | 0.001 g | under 0.001 g |
| Solid with voids | 15 to 22 g | 5 to 18 g | 1 to 10 g | 0.2 to 3 g |
| Wall made of 20 nm strands | 3.6 to 4.2 g | 0.9 to 2.3 g | 0.2 to 0.7 g | 0.06 to 0.15 g |

With the same assumptions for both, the strands hold about 4 to 21 times less than solid tungsten with voids. A void is sealed, so hydrogen has to climb back into the metal to leave (1.80 to 2.09 eV). An open pore lets it pair up and drift out (1.40 eV).

A 0.1 mm skin barely helps (16 g instead of 18 g at 1000 K), because neutrons still make voids in the solid metal behind it.

Limits: if fuel gas also fills the pores and the pore walls are at the sticky end of published values (1.51 eV), the strands can hold more than solid tungsten. Voids are present from day one, at the size measured near 0.9 dpa.

## 8. The most realistic wall so far
Everything above treats the wall as one temperature. In a real wall the plasma side is hot and the back is colder, and the open pores hold fuel gas. `realistic_wall.py` adds both, with voids, for a 1 cm wall with its plasma side at 900 K.

![Realistic wall](realistic_wall.png)

| Strand layer on solid tungsten | Fuel moving through the metal | Fuel gas in the open pores | Both together, middle guess | Both together, full range | Coldest strand |
|---|---|---|---|---|---|
| None (all solid) | 15 to 22 g | no open pores | 19 g | 15 to 22 g | no strands |
| 0.1 mm | 14 to 20 g | under 1 g | 17 g | 14 to 21 g | 898 K |
| 1 mm | 6.9 to 8.2 g | 0.5 to 9 g | **9 g** | **7 to 18 g** | 883 K |
| 2 mm | about 5 g | 1 to 20 g | 8 g | 6 to 26 g | 866 K |
| 3 mm | about 4 g | 2 to 34 g | 9 g | 6 to 38 g | 850 K |
| 10 mm (all strands) | about 4 g | 14 to 250 g | 43 g | 18 to 250 g | 732 K |

With 1 mm of strands, the middle guess is about half of what solid tungsten holds. In the worst case it is close to a tie. Thicker layers get too cold at the back, and cold pore walls hold on to far more gas. This replaces the all-strand wall in section 7.

**Changed on December 29, 2026:** an earlier version kept the two kinds of stuck fuel apart and said 1 mm beats solid tungsten in both. That left out the solid metal behind the strands in the gas estimate, which holds 6 to 7 g by itself. Adding them counts the pore walls twice, so the 1 mm total is up to about 0.8 g too high.

Inputs: 0.44 MW/m2 hits the wall (one fifth of 140 MW of fusion power over 63 m2). Solid tungsten conducts 120 W/m/K and the strands about 26 W/m/K. Gas pressure is 0.01 to 0.1 Pa, estimated for the main wall from Alcator C-Mod: pressures up to 30 to 60 mTorr in the [divertor](https://core.ac.uk/download/78060594.pdf) and about 0.008 times that at the [main wall](https://www.ipfn.tecnico.ulisboa.pt/cfn/EPS2001/fin/pdf/P4.086.pdf).

Limits: near the divertor, where gas pressure is above about 1 Pa, even 1 mm can hold more than solid tungsten. Heating by neutrons inside the metal is left out and would make the temperature drop larger. Void amounts are set for 900 K at every depth. Wear, cracking and helium bubbles from neutron reactions are not included. No nanoporous wall has been tested this way yet.

## Related projects
- [tungsten-radiation-damage](https://github.com/RylanFaye/tungsten-radiation-damage): vacancies in bulk and nanoporous tungsten
- [tokamak-neutron-damage](https://github.com/RylanFaye/tokamak-neutron-damage): neutron damage in a SPARC-size tokamak

Lab data file from the FESTIM V&V report (MIT License, festim-dev).
