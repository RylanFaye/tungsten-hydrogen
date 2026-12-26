# Hydrogen trapping in neutron-damaged tungsten

How much fusion fuel gets stuck in a damaged tungsten wall? Built with FESTIM. Work in progress.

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

Limits: it follows one helium atom at a time, so it leaves out helium atoms sticking to each other and forming bubbles. The 50 nm strands are shown as a range because their vacancy count has not been simulated yet.

## Related projects
- [tungsten-radiation-damage](https://github.com/RylanFaye/tungsten-radiation-damage): vacancies in bulk and nanoporous tungsten
- [tokamak-neutron-damage](https://github.com/RylanFaye/tokamak-neutron-damage): neutron damage in a SPARC-size tokamak

Lab data file from the FESTIM V&V report (MIT License, festim-dev).
