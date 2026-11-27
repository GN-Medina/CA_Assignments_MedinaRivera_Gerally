"""
Gerally Medina Rivera

Homework 6 for Computational Astrophysics
ASTR 178100
Prof. A. Maller
"""

# Imports

import argparse
import numpy as np
import matplotlib.pyplot as plt

# Functions

def f(r,t, G, M, L):

    x, y, vx, vy = r

    d_x = vx
    d_y = vy

    R = np.sqrt(x**2 + y**2)
    a = -G*M / (R**2 * np.sqrt(R**2 + (1/4)*L**2))

    d_vx = a * x
    d_vy = a * y

    return np.array([d_x, d_y, d_vx, d_vy])

def rk_solver(f, r, t_arr, h, *args):
    x_list = []
    y_list = []

    for t in t_arr:
        x_list.append(r[0])
        y_list.append(r[1])

        k1 = h * f(r, t, *args)
        k2 = h * f(r + 0.5 * k1, t + 0.5 * h, *args)
        k3 = h * f(r + 0.5 * k2, t + 0.5 * h, *args)
        k4 = h * f(r + k3, t + h, *args)
        r += (k1 + 2 * k2 + 2 * k3 + k4) / 6

    return x_list, y_list

# Main Code

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--gravity', type=float, default=1,
                        help="Value of gravity. In this code we are working in units of G = 1, so the default is 1.")
    parser.add_argument('--rod-length', type=float, default=2,
                        help="Length of the rod the ball bearing is orbeting around. Default is 2.")
    parser.add_argument('--rod-mass', type=float, default=10,
                        help="Mass of the rod the ball bearing is orbeting around. Default is 10.")
    parser.add_argument('--time-limit', type=float, default=10,
                        help="Upper limit of the the length of time the position of the ball bearing will be calculated"
                             " for. Default is 10.")
    parser.add_argument('--time-amount', type=float, default=1000,
                        help="Amount of values in the time interval. Default is 1000.")
    parser.add_argument('--x-i', type=float, default=1,
                        help="Initial x coordinate condition. Default is 1.")
    parser.add_argument('--y-i', type=float, default=0,
                        help="Initial y coordinate condition. Default is 0.")
    parser.add_argument('--vx-i', type=float, default=0,
                        help="Initial velocity in x direction condition. Default is 0.")
    parser.add_argument('--vy-i', type=float, default=1,
                        help="Initial velocity in y direction condition. Default is +1.")
    parser.add_argument('--save-plot', action='store_true',
                        help="If used, saves the plot of the orbit to the code's directory.")

    args = parser.parse_args()

    G, M, L = args.gravity, args.rod_mass, args.rod_length

    a, b, N = 0.0, args.time_limit, args.time_amount
    h = (b - a)/N
    t_arr = np.arange(a, b, h)

    r_0 = np.array([args.x_i, args.y_i, args.vx_i, args.vy_i], dtype=float)       # [x, y, vx, vy]

    x_list, y_list = rk_solver(f, r_0, t_arr, h, G, M, L)

    # Plot
    plt.figure(figsize=(6, 6))
    plt.plot(x_list, y_list)
    plt.plot(0, 0, "ko")          # rod

    plt.xlabel('x')
    plt.ylabel('y')
    plt.title('Orbit of a point mass ball bearing around a rod')

    if args.save_plot:
        plt.savefig(f'SpaceGarbageOrbit.png', dpi=300, bbox_inches='tight')
    plt.show()

# End of Code