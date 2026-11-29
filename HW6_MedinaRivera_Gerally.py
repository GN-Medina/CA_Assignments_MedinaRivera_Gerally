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
    """
    Function that returns the four first-order equations for a point mass ball bearing orbiting a steel rod in zero
    gravity.

    Args:
        r (array-like): List of x, y, vx, and vy at the current state.
        t (float): Time. Unused, but included for convention.
        G (float): Gravitational constant.
        M (float): Mass of the rod.
        L (float): Length of the rod.

    Returns:
        An array of dx/dt, dy/dt, dvx/dt, and dvy/dt.
    """

    x, y, vx, vy = r

    d_x = vx    # dx/dt
    d_y = vy    # dy/dt

    R = np.sqrt(x**2 + y**2)
    a = -G*M / (R**2 * np.sqrt(R**2 + (1/4)*L**2))

    d_vx = a * x    # dvx/dt
    d_vy = a * y    # dvy/dt

    return np.array([d_x, d_y, d_vx, d_vy])

def rk4_solver(f, r, t_arr, h, *args):
    """
    Function that uses 4th order Runge-Kutta to solve the given first order equation(s).

    Args:
        f (function): Function for first order equations, expects the form f(r, t, *args).
        r (array-like): List of x, y, vx, and vy initial conditions.
        t_arr (np.array): Array of time values at which to record the solution.
        h (float): Step size.
        *args: Additional arguments possibly needed in the given function.

    Returns:
        x_list (list): List of x values at each time in t_arr.
        y_list (list): List of y values at each time in t_arr.
    """

    r = r.copy()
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
    parser.add_argument('--time-steps', type=float, default=1000,
                        help="Number of time steps. Default is 1000.")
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

    # Assign values
    G, M, L = args.gravity, args.rod_mass, args.rod_length

    a, b, N = 0.0, args.time_limit, args.time_steps
    h = (b - a)/N
    t_arr = np.arange(a, b, h)

    r_0 = np.array([args.x_i, args.y_i, args.vx_i, args.vy_i], dtype=float)       # [x, y, vx, vy]

    # Solve the ODEs
    x_list, y_list = rk4_solver(f, r_0, t_arr, h, G, M, L)

    # Plot
    plt.figure(figsize=(6, 6))
    plt.plot(x_list, y_list, linestyle=(0, (10, 9)), color='black', linewidth=0.9, label="Ball bearing's path")
    plt.plot(0, 0, color='slategrey', marker='o', markersize=8, linestyle='none', label="Rod")
    plt.plot(args.x_i, args.y_i, color='cornflowerblue', marker='o', markersize=4, linestyle='none',
             label="Intial position")
    plt.plot(x_list[-1], y_list[-1], color='salmon', marker='o', markersize=4, linestyle='none',
             label="Final position")

    plt.xlabel('x')
    plt.ylabel('y')
    plt.title('Orbit of a point mass ball bearing around a rod', fontsize=13)
    plt.legend(fontsize=8)

    if args.save_plot:
        plt.savefig(f'SpaceGarbageOrbit.png', dpi=300, bbox_inches='tight')
    plt.show()

# End of Code