# 407-ProteinFolding

Final project for PHY407 (Fall 2026), Protein Folding.

A Markov Chain Monte Carlo simulation with simulated annealing that folds a simplified 2D protein, starting from a shape you choose.

## The model

- A protein is a chain of N identical monomers on a rectangular `width` × `height` lattice (25 × 25 by default).
- Monomer `i` is bonded to monomers `i-1` and `i+1`. Bonded monomers are always one lattice step apart, and no two monomers share a site.
- Every pair of monomers that are next to each other on the lattice but **not** bonded adds ε = −1 to the energy, so E = ε × (number of such contacts).

Temperatures are in units of |ε|/k<sub>B</sub>.

## How the simulation works

Each Monte Carlo step:

1. Lower the temperature following the cooling schedule, where t is the step number. The default is exponential, T = T<sub>start</sub> · e<sup>−t/τ</sup>, but linear and inverse schedules are also available.
2. Pick a random monomer and a random diagonal step (±1, ±1). The move is allowed only if the new site is inside the lattice, empty, and one step from the monomer's bonded neighbours. For a monomer in the middle of the chain, this is a "corner flip" across a bend. For an end monomer, it's a 90° turn around its neighbour. A move that isn't allowed counts as a rejected step.
3. Accept or reject an allowed move with the Metropolis rule: always accept if the energy doesn't go up, otherwise accept with probability e<sup>−ΔE/T</sup>. A rejected move is undone.
4. Record T, E and a copy of the protein.

The run stops when T reaches T<sub>final</sub>. That takes about τ · ln(T<sub>start</sub>/T<sub>final</sub>) steps with the exponential schedule, τ · (1 − T<sub>final</sub>/T<sub>start</sub>) with linear and τ · (T<sub>start</sub>/T<sub>final</sub> − 1) with inverse.

## Files

| File | Contents |
|---|---|
| [`src/protein_folding_toolkit.py`](src/protein_folding_toolkit.py) | The settings, `build_protein(moves)` for the starting shape, `plot_states()` for the animation. Running it runs the simulation. |
| [`src/protein.py`](src/protein.py) | The `Protein` class: monomer positions, `is_valid()`, `calc_energy()` and `Plot()`. If the energy is already known, it can be passed as `E`, which skips `is_valid()` and `calc_energy()` and makes the annealing faster. |
| [`src/annealing_functions.py`](src/annealing_functions.py) | `acceptance()` (Metropolis rule), the cooling schedules `exponential_cooling()`, `linear_cooling()` and `inverse_cooling()`, and `discreteAnnealing()` (the simulation loop). |
| [`test/tests.py`](test/tests.py) | Tests of the simulation. Running it runs them all. |
| [`test/analysis.py`](test/analysis.py) | Runs the simulation 50 times per case and prints the final energy and run time (about 20 seconds). |

## Running it

You need Python 3, NumPy and Matplotlib. To install them:

```bash
pip install -r requirements.txt
```

Then run:

```bash
python src/protein_folding_toolkit.py
```

It shows four figures one after another (close each window to see the next): the starting structure, the final structure, the cooling schedule and the energy against Monte Carlo step.

### Settings

The settings are at the top of `protein_folding_toolkit.py`:

```python
Tstart = 100                   # initial temperature
Tfinal = 0.1                   # final temperature: the run stops once T reaches this
tau = 1000                     # time constant of the cooling schedule, in Monte Carlo steps
max_steps = 500000             # maximum number of Monte Carlo steps
schedule_name = 'exponential'  # or 'linear' or 'inverse'
moves = 'RUUULURRRDDRDRR'      # starting shape: one letter per bond (see below)
width, height = 25, 25         # lattice size, in sites
seed_num = 1                   # seed for the random number generator
```

Bad settings stop the run before it starts, with an error saying what's wrong: a `schedule_name` other than these three, temperatures that aren't positive, `Tfinal` not below `Tstart`, `tau` not positive, or a schedule that wouldn't reach `Tfinal` within `max_steps` steps.

### Starting shape

Set `moves` to a string of moves, one letter per bond: **R**ight, **L**eft, **U**p, **D**own. You start at one end of the chain and say which way each next monomer goes. A string of length N − 1 gives N monomers, centred in the `width` × `height` lattice.

```python
moves = 'RUUULURRRDDRDRR'          # 16 monomers
moves = 'RURRRURRRRRRRURRRRRRRR'   # 23 monomers
moves = 'R' * 14                   # straight chain of 15
```

A string can't produce a broken chain, since every letter is one lattice step. A letter other than R, L, U or D, or a shape that runs into itself or leaves the lattice, stops the program with an error saying what's wrong.

## Example output

Running `python src/protein_folding_toolkit.py` with the settings above (starting shape `'RUUULURRRDDRDRR'`, 16 monomers) shows these four figures. The run took 6,908 Monte Carlo steps, and the energy went from −1 to −8.

| Starting structure | Final structure |
|---|---|
| ![Starting structure of the protein](figures/initial_structure.png) | ![Final structure of the protein](figures/final_structure.png) |
| **Cooling schedule** | **Energy** |
| ![Temperature against Monte Carlo step](figures/cooling_schedule.png) | ![Energy against Monte Carlo step](figures/energy.png) |

### Linear and inverse schedules

These are the same starting shape and seed with `schedule_name = 'linear'` and `'inverse'`. The same `tau` gives very different run lengths for each schedule, so `tau` is set to make every run about 7,000 steps long:

| Schedule | `tau` | Monte Carlo steps | Final energy |
|---|---|---|---|
| exponential | 1000 | 6,908 | −8 |
| linear | 7000 | 6,994 | −6 |
| inverse | 7 | 6,993 | −7 |

With `tau = 1000`, the linear run would stop after 1,000 steps. The inverse run would need 999,000 steps, which is over the 500,000-step limit, so it stops with an error.

| Linear (`tau = 7000`) | Inverse (`tau = 7`) |
|---|---|
| ![Final structure with the linear schedule](figures/final_structure_linear.png) | ![Final structure with the inverse schedule](figures/final_structure_inverse.png) |
| ![Temperature against Monte Carlo step, linear schedule](figures/cooling_schedule_linear.png) | ![Temperature against Monte Carlo step, inverse schedule](figures/cooling_schedule_inverse.png) |
| ![Energy against Monte Carlo step, linear schedule](figures/energy_linear.png) | ![Energy against Monte Carlo step, inverse schedule](figures/energy_inverse.png) |
