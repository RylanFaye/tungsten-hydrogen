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

## Related projects
- [tungsten-radiation-damage](https://github.com/RylanFaye/tungsten-radiation-damage): vacancies in bulk and nanoporous tungsten
- [tokamak-neutron-damage](https://github.com/RylanFaye/tokamak-neutron-damage): neutron damage in a SPARC-size tokamak

Lab data file from the FESTIM V&V report (MIT License, festim-dev).
