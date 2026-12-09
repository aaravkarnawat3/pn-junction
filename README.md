# 1D silicon PN junction simulator

Drift-diffusion simulator for an abrupt silicon PN junction, written in C11
(standard library + libm only).

- **Stage 1:** equilibrium (potential, field, carriers, band diagram)
- **Stage 2:** bias sweeps, I-V and C-V
- **Stage 3:** doping and temperature studies, ni(T)

## Build and run

```bash
make test        # build and run the tests (34 + 33 + 47 checks, ~45 s)
make run         # write results/*.csv (~65 s)
make plot        # write plots/*.png (needs numpy + matplotlib)
```

Single runs:

```bash
./pnsim equilibrium --Na 1e17 --Nd 1e15 --verbose
./pnsim bias --V 0.5 --srh 0
./pnsim iv --srh 1 --Vmin -1 --Vmax 0.6
./pnsim cv --Vmin -5
./pnsim equilibrium --T 400
./pnsim study-T        # Na = Nd = 1e16, T = 200..500 K
./pnsim study-doping   # 300 K, symmetric and one-sided doping
./pnsim iv-T           # I-V at 250..400 K
./pnsim ni             # Eg(T) and ni(T), 150..700 K
```

Options (lengths in µm): `--T --Na --Nd --ni --ni300 --Lp --Ln --Eg --ppd
--mun --mup --srh --taun --taup --V --Vmin --Vmax --dV --out --verbose`.
Run `./pnsim` with no arguments to see them all.

## Files

| File | Contents |
|------|----------|
| `src/params.*` | inputs, defaults, command line parsing |
| `src/scaling.*` | scale factors (Vt, N0, LD) |
| `src/device.*` | mesh, doping, carrier densities |
| `src/tridiag.*` | Thomas algorithm |
| `src/poisson.*` | Poisson equation + Newton |
| `src/equilibrium.*` | V = 0 solve |
| `src/analysis.*` | field, charge, depletion width, reference formulas |
| `src/continuity.*` | Scharfetter-Gummel fluxes, SRH, continuity solves |
| `src/gummel.*` | Gummel loop and bias ramping |
| `src/diode.*` | terminal current, charges, diode formulas |
| `src/sweep.*` | I-V and C-V sweeps |
| `src/material.*` | Eg(T) and ni(T) |
| `src/study.*` | one device vs all the analytic references |
| `src/output.*` | CSV output |
| `src/main.c` | command line driver |
| `tests/` | test suites for each stage |
| `scripts/plot_results.py` | CSV to PNG |

## Model

Defaults: T = 300 K, Na = Nd = 1e16 cm⁻³, ni = 1e10 cm⁻³, 2 µm per side,
μn = 1350, μp = 480 cm²/Vs, τn = τp = 1e-7 s (my assumption, not given).

```
eps ψ'' = -q (p - n + Nd - Na)
n = ni exp((ψ - φn)/Vt),   p = ni exp((φp - ψ)/Vt)
dJn/dx = qR,   dJp/dx = -qR
R = (n p - ni²) / (τp (n + ni) + τn (p + ni))      (SRH, --srh 0|1)
```

Contacts are ideal ohmic (neutral, in equilibrium), ψ = Vt asinh(C / 2ni).
V is applied to the p contact, the n contact is ground.

For temperature, Eg(T) uses Varshni's formula and ni(T) is anchored at
ni(300 K) = 1e10:

```
ni(T) = ni300 (T/300)^1.5 exp[Eg(300)/(2k·300) - Eg(T)/(2kT)]
```

## Numerics

- Everything is scaled: ψ by Vt, densities by N0 = max(Na, Nd), lengths by
  the Debye length LD (41 nm by default).
- Uniform mesh on each side with h ≤ LD/10 (981 nodes), and a node on the
  junction.
- Box method for Poisson, damped Newton (steps capped at 1 Vt), Thomas
  algorithm for the tridiagonal systems.
- Scharfetter-Gummel fluxes, written in terms of φn and φp with `expm1`.
  Solving for densities directly loses more than the whole reverse current
  to rounding.
- Gummel iteration (Poisson, electrons, holes, repeat) to 1e-10 Vt, with
  bias steps of 10 mV.
- C = q d(∫n dx)/dV by central difference, which is what a C-V meter would
  measure.

## Results

Default device:

| Check | Error |
|-------|-------|
| Emax and W vs exact first integral of Poisson | 1.6e-5 |
| W vs depletion formula with Vbi - 2Vt | 1.6e-5 |
| W vs depletion formula with plain Vbi | 3.7% (expected, the 2Vt term) |
| Mesh refinement | order 2.00 |
| Current uniformity across the device | ≤ 5e-12 |
| J vs short-base diode, -2 V to +0.4 V | ≤ 1.8e-5 |
| C vs eps/W, 0 to -5 V | ≤ 9e-6 |

Things I found along the way:

- The Mott-Schottky intercept is Vbi - 2Vt, not Vbi.
- In a one-sided junction (Na = 1e17, Nd = 1e15) the p⁺ side only bends by
  about 1.25 Vt, holes spill over the junction, and the depletion formula
  for W is off by 46%. The solver still matches the exact result.
- Because of that spill-over, C = -dQn/dV is 6x too small in a p⁺n junction,
  so I switched to counting electrons through the contact.
- At 500 K the diffusion capacitance makes C(0 V) 14% larger than eps/W.
- The slope of an Arrhenius plot of ni is not Eg(300) but Eg extrapolated
  to 0 K (1.2 eV).

## Limitations

- Boltzmann statistics, full ionization, no bandgap narrowing (so 1e18 and
  above isn't really accurate, and nothing below ~150 K).
- Constant mobility and lifetime, even when T changes.
- SRH only: no Auger, surface recombination or breakdown.
- Gummel gets slow at high injection (14 iterations at 0.7 V).
- Abrupt junction, ideal ohmic contacts, 1D.
- With 1e15 doping the 2 µm sides are short; use `--Lp`/`--Ln` to make
  them longer.
