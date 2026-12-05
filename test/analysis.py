"""
Protein folding final project for PHY407, by Victor Choairy - 1011464149

Runs the simulation many times with different seeds, to see how the final energy and the run time depend on the
initial temperature, starting shape, cooling schedule, number of monomers and lattice size.

Requirements: the same as protein_folding_toolkit.py.
Outputs: one printed line per case, with the mean and standard deviation of the final energy and the time per run.
"""
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).parent.parent / 'src')) # so the files in src can be imported
from random import seed
from statistics import mean, stdev
import time
from annealing_functions import discreteAnnealing, exponential_cooling, linear_cooling, inverse_cooling
from protein_folding_toolkit import build_protein

runs = 50 # number of runs for each case
default = 'RUUULURRRDDRDRR' # the default starting shape
straight = 'R' * 15 # straight shape with same number of monomers as default


def repeat(label, moves=default, size=25, schedule=exponential_cooling, tau=1000, Tstart=100):
    """Run the simulation `runs` times on a size x size lattice and print the results"""
    protein, N = build_protein(moves, size, size)
    energies = [] # final energy of each run
    lowest = [] # lowest energy reached during each run
    times = [] # time taken by each run, in ms
    for seed_num in range(runs):
        seed(seed_num)
        start = time.time()
        stateList, tList, tempList, EList = discreteAnnealing(protein, tau, Tstart, 0.1, schedule)
        times.append(1000 * (time.time() - start))
        energies.append(EList[-1])
        lowest.append(min(EList))
    stayed = sum(E == low for E, low in zip(energies, lowest)) # runs that ended at the lowest energy they reached
    print(f'{label:<25} mean E = {mean(energies):5.2f}   std = {stdev(energies):.2f}   '
          f'lowest E = {mean(lowest):5.2f}   ended there = {stayed}/{runs}   time = {mean(times):.0f} ms')


if __name__ == "__main__":
    for Tstart in [1, 10, 100]:
        repeat(f'default, Tstart = {Tstart}', Tstart=Tstart)
        repeat(f'straight, Tstart = {Tstart}', moves=straight, Tstart=Tstart)

    # tau is chosen so that every run is about 7000 steps
    repeat('exponential', schedule=exponential_cooling, tau=1000)
    repeat('linear', schedule=linear_cooling, tau=7000)
    repeat('inverse', schedule=inverse_cooling, tau=7)

    for N in [20, 40, 80]:
        repeat(f'{N} monomers', moves=('RU' * N)[:N - 1], size=50)

    for size in [25, 50, 100]:
        repeat(f'{size} x {size} lattice', size=size)
