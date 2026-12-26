# Hydrogen trapping in neutron-damaged tungsten

How much fusion fuel gets stuck in a damaged tungsten wall? Built with FESTIM. Work in progress.

## 1. Check against a real experiment
`tungsten_tds.py` repeats the FESTIM validation case for Ogorodnikova et al. (2003). Total deuterium released is within 5% of the lab data. The trap values were fitted to this experiment, so this checks the setup and is not a prediction.

![Lab check](tungsten_tds.png)

## 2. Fresh vs damaged wall
`wall_hydrogen.py` runs a 1 cm wall for one year of nonstop plasma at 600, 800 and 1000 K.

![Wall results](wall_hydrogen.png)

Assumptions: 2,000 vacancies per million atoms at every temperature, 1.43 eV to escape, 1e21 atoms per m2 per second, one temperature through the whole wall. Trapping and escape rates are both slowed 1000x so the solver converges, which keeps their balance the same.

## Related projects
- [tungsten-radiation-damage](https://github.com/RylanFaye/tungsten-radiation-damage): vacancies in bulk and nanoporous tungsten
- [tokamak-neutron-damage](https://github.com/RylanFaye/tokamak-neutron-damage): neutron damage in a SPARC-size tokamak

Lab data file from the FESTIM V&V report (MIT License, festim-dev).
