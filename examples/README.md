# Examples

The tables the README uses, each with the law it was made from or
measured under. `make_examples.py` writes the three generated tables.

| Table | Target | Rows | The law | Source |
|---|---|---|---|---|
| `gravity.tsv` | `force` | 60 | `force = m1*m2/r**2` | generated, every cell to 6 significant digits |
| `planets.csv` | `T_yr` | 8 | `T_yr = a_AU**(3/2)`, Kepler's third law | NASA's planetary fact sheet, three or four digits |
| `planets_2_digits.tsv` | `T_years` | 9 | `T_years = a_AU**(3/2)` | the planets and Pluto, both columns rounded to two digits (generated) |
| `gas_1pct_noise.tsv` | `P_kPa` | 441 | `P_kPa = R*T_K/V_L`, R = 8.314 J/(mol K) | generated, 1% Gaussian noise on the pressure |
| `hubble_1929.tsv` | `velocity_kms` | 24 | none: Hubble's galaxies scatter about a trend | Hubble (1929), Table 1 |

Each runs as `keplearn --target <Target> --format summary < <Table>`.
