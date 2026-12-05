"""
Protein folding final project for PHY407, by Victor Choairy - 1011464149

Tests of the simulation: energies that are known, inputs that must be rejected, the rules the chain must follow
during a run, and a comparison with an exact result. Run this file to run all the tests.

Requirements: the same as protein_folding_toolkit.py.
Outputs: one printed line per test that passes. The program stops with an AssertionError at the first one that fails.
"""
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).parent.parent / 'src')) # so the files in src can be imported
from math import exp
from random import seed
from annealing_functions import discreteAnnealing, acceptance, exponential_cooling, linear_cooling, inverse_cooling
from protein import Protein
from protein_folding_toolkit import build_protein


def is_rejected(function, *args):
    """True if function(*args) raises a ValueError"""
    try:
        function(*args)
    except ValueError:
        return True
    return False


# 1. energies that can be counted by hand
assert build_protein('R' * 14)[0].energy == 0 # straight chain
assert build_protein('LURRRRRRRURRDL')[0].energy == -3 # Figure 2 of the project description
assert build_protein('RRULLURR')[0].energy == -4 # 3 x 3 square
assert build_protein('RRRUUULLLDDRRUL')[0].energy == -9 # 4 x 4 square, the lowest energy for 16 monomers
print('passed: known energies')

# 2. starting shapes that break the rules are rejected
assert is_rejected(build_protein, 'RRX') # not a direction
assert is_rejected(build_protein, 'RULD') # runs into itself
assert is_rejected(build_protein, 'R' * 25) # 26 monomers in a row don't fit in 25 sites
assert is_rejected(Protein, [(0, 0), (1, 1)]) # bonded monomers not one step apart
print('passed: invalid starting shapes are rejected')

# 3. settings that would give a run that never ends are rejected
protein, N = build_protein('RUUULURRRDDRDRR')
assert is_rejected(discreteAnnealing, protein, 1000, -100, 0.1) # negative temperature
assert is_rejected(discreteAnnealing, protein, 1000, 100, 0) # final temperature of 0
assert is_rejected(discreteAnnealing, protein, 1000, 0.1, 100) # final temperature above the initial one
assert is_rejected(discreteAnnealing, protein, 0, 100, 0.1) # tau of 0
assert is_rejected(discreteAnnealing, protein, 1000, 100, 0.1, inverse_cooling) # needs 999 000 steps
print('passed: invalid settings are rejected')

# 4. at every step of a run, the chain is valid, its energy is right, and at most one monomer has moved
for schedule, tau in [(exponential_cooling, 1000), (linear_cooling, 7000), (inverse_cooling, 7)]:
    seed(1)
    start = list(protein.coords)
    stateList, tList, tempList, EList = discreteAnnealing(protein, tau, 100, 0.1, schedule)
    assert len(stateList) == len(tList) == len(tempList) == len(EList)
    for i in range(1, len(stateList)):
        assert stateList[i].is_valid()
        assert stateList[i].calc_energy() == EList[i]
        assert sum(a != b for a, b in zip(stateList[i].coords, stateList[i - 1].coords)) <= 1
        assert tempList[i] <= tempList[i - 1]
    assert tempList[0] == 100 and tempList[-1] == 0.1
    assert protein.coords == start # the starting protein isn't changed
print('passed: the chain, energy and temperature are right at every step')

# 5. the same seed gives the same run
seed(1)
first = discreteAnnealing(protein, 1000, 100, 0.1)[3]
seed(1)
assert discreteAnnealing(protein, 1000, 100, 0.1)[3] == first
print('passed: the same seed gives the same run')

# 6. the Metropolis rule accepts a move that raises the energy by 1 at T = 1 with probability exp(-1)
seed(1)
accepted = sum(acceptance(1, 0, 1) for _ in range(100000)) / 100000
assert abs(accepted - exp(-1)) < 0.01
assert acceptance(-1, 0, 1) and acceptance(0, 0, 1) # never rejects a move that doesn't raise the energy
print(f'passed: Metropolis rule accepts {accepted:.3f} of moves, expected {exp(-1):.3f}')

# 7. at a constant temperature, the simulation must follow the Boltzmann distribution. A chain of 4 monomers has
# 36 shapes: 8 have one contact (E = -1) and 28 have none, so at T = 1 it has a contact 8e/(8e + 28) of the time
def constant(Tstart, tau, t):
    """Stay at Tstart for tau steps, then drop to 0 to end the run"""
    return Tstart if t < tau else 0

seed(1)
protein, N = build_protein('RRR', 200, 200) # large lattice, so the walls don't matter
EList = discreteAnnealing(protein, 200000, 1, 0.1, constant)[3]
measured = EList.count(-1) / len(EList)
expected = 8 * exp(1) / (8 * exp(1) + 28)
assert abs(measured - expected) < 0.01
print(f'passed: 4 monomers at T = 1 have a contact {measured:.3f} of the time, expected {expected:.3f}')
