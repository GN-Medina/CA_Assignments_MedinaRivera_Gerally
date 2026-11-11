"""
Gerally Medina Rivera

Homework 5 - Part 2 for Computational Astrophysics
ASTR 178100
Prof. A. Maller
"""

# Imports

import argparse
import numpy as np
from HW5_Part1_MedinaRivera_Gerally import step
import time

# Constants
SIGMA_T = 6.652e-25  # Thomson cross-section in cm^2
R_SUN = 696340 * 100000  # Sun radius in cm
C = 3e10  # Speed of light in cm/s

rng = np.random.default_rng()

# Functions

def transmitted_photon_distance(l, width_slab):
    """
    Function that calculates the total distance of a photon through a slab of given thickness and a constant electron
    density.

    Args:
        l (float): Mean free path value of the area the photon is traversing.
        width_slab (float): Thickness of the slab, should be in the same units as the mean free path.

    Returns:
        total_flight (float): Total distance of a photon that is transmitted. The travel distance is trimmed at the wall.
        If the photon is reflected, it is discarded. If l = 1, the distance is in units of l, which is also the travel
        time in units of l/c.
    """

    while True:
        s = step(l, rng.random())
        cos_theta = 1
        z = s * cos_theta                         # initial step inside the slab

        total_flight = s

        z_prev = 0

        while 0 <= z <= width_slab:
            cos_theta = 2*rng.random() - 1        # cosine
            s = step(l, rng.random())
            new_z = z + s * cos_theta

            total_flight += s

            z_prev = z
            z = new_z

        if z >= width_slab:
            total_flight -= s * (1 - (width_slab - z_prev)/(s*cos_theta))
            break

    return total_flight

def l(r):
    n_e = 2.5e26 * np.exp(- r / (0.096*R_SUN))
    return 1/(n_e*SIGMA_T)

def time_photon_sun(arr, width_slab, max_time, shell_thickness):
    """
    Function that calculates the total time it takes for a photon to escape the Sun. It assumes the photon does not
    backtrack between the user input slab width (in mean free paths). It uses shells and a Gaussian approximation in the
    escape-time calculation.

    Args:
        arr (np.array): Array of transmitted-photon flight distances, in units of mean free path (l).
        width_slab (float): Thickness of the slab, should be in units of mean free path (l).
        max_time (float): Maximum time allowed for the time calculation to run, in seconds.
        shell_thickness (float): Thickness of shell used for calculation, in cm.

    Returns:
        rad_reached (float): Radius the photon has reached. If the loop doesn't time out, it should be the R
        input, in cm.
        total_time (float): Total time it took the photon to travel the total distance, in seconds.
    """

    rad_reached = 0

    mu = arr.mean()
    sigma = arr.std()

    total_time = 0

    delta_t = 0
    loop_start = time.time()
    while rad_reached < 0.9*R_SUN and delta_t < max_time:
        dr = min(shell_thickness, 0.9 * R_SUN - rad_reached)

        l_r = l(rad_reached + dr/2)
        N = dr / (width_slab*l_r)
        z = rng.normal()
        shell_sum = N * mu + np.sqrt(N) * sigma * z

        total_time += (shell_sum*l_r) / C
        rad_reached += dr
        delta_t =  time.time() - loop_start

    return rad_reached, total_time

def calc_time(begin, end):
    return end - begin

def positive_int(text):
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("Value must be positive.")
    return value

def positive_float(text):
    value = float(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("Value must be positive.")
    return value

# Main Code

if __name__ == '__main__':
    begin = time.time()

    parser = argparse.ArgumentParser()
    parser.add_argument('--runs', type=positive_int, default=1000,
                        help="Amount of runs performed to obtain an array of transmitted-photon flight distances. "
                             "Default is 1000.")
    parser.add_argument('--thickness', type=positive_int, default=10,
                        help="Width, in mean free paths, used to obtain array of transmitted-photon flight distances."
                             " Default is 10.")
    parser.add_argument('--max-time', type=positive_int, default=300,
                        help="Maximum time allowed for the time calculation to run, in seconds. "
                             "Default is 300 seconds.")
    parser.add_argument('--shell', type=positive_float, default=1e7,
                        help="Thickness of shell used in calculating the time it takes the photon to travel the Sun's "
                             "radius. Default is 1e7 cm.")

    args = parser.parse_args()

    arr_runs_begin = time.time()
    flight_arr = np.fromiter((transmitted_photon_distance(1, args.thickness) for _ in range(args.runs)),
                             dtype=float, count=args.runs)
    arr_runs_end = time.time()

    time_calc_begin = time.time()
    final_rad, total_travel_time = time_photon_sun(flight_arr, args.thickness, args.max_time, args.shell)
    time_calc_end = time.time()

    if final_rad < 0.9*R_SUN:
        print(f'Loop timed out, the radius reached was {final_rad:.2f} cm, so the photon did not reach the necessary '
              f'radius. It took {total_travel_time:.4f} seconds for the photon to reach that radius.')

    else:
        print(f'The time it takes a photon to escape from the Sun, with no backtracking between {args.thickness} mean '
              f'free path slabs, is {total_travel_time:.4f} seconds.')

    end = time.time()
    print(f'This code took {calc_time(begin,end):.4f} seconds to run, with the library creation taking '
          f'{calc_time(arr_runs_begin, arr_runs_end):.4f} seconds and the calculation of a photon traversing the Sun '
          f'taking {calc_time(time_calc_begin, time_calc_end):.4f} seconds.')