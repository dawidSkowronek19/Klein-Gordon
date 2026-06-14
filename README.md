# 2D Scalar Field Simulation (Domain Wall Evolution)

## About the Project
This project is a high-performance numerical solver written in C++, simulating the dynamics of a two-dimensional, nonlinear scalar field with time-dependent damping.

The code is highly optimized for computational efficiency:
* **Parallel Computing:** Uses **OpenMP** directives to parallelize the spatial grid solver ($1000 \times 1000$) across multiple CPU cores.
* **Asynchronous I/O:** Saving thousands of simulation frames to binary files is handled in the background using a *Producer-Consumer* architecture. The main computational thread pushes data to a `std::queue`, which is then processed and written to disk by dedicated worker threads (`std::thread`), synchronized via `std::mutex` and `std::condition_variable`.

## Physics Background
The program solves a damped nonlinear wave equation (often found in cosmological models and condensed matter physics, e.g., the Kibble-Zurek mechanism). The field evolution equation for $u(x, y, t)$ takes the form:

$$\frac{\partial^2 u}{\partial t^2} + \frac{\gamma}{t} \frac{\partial u}{\partial t} - c^2 \nabla^2 u + \frac{\partial V(u)}{\partial u} = 0$$

Where:
* $\gamma/t$ represents a time-decaying damping coefficient (simulating an expanding universe, for example).
* $V(u)$ is a double-well potential, whose derivative in the code is $20(u^3 - u)$.

**Phenomenon:** The field is initialized with random thermal noise (a highly symmetric state). As the system evolves and "cools down," the field locally settles into one of the two potential minima (e.g., $+1$ or $-1$). The boundaries separating these regions form topological defects known as **domain walls**. The program continuously calculates and logs the total surface area of these walls.

## System Requirements
To compile and run this code, you will need:
* A C++ compiler with **C++17** support (e.g., GCC, Clang).
* **OpenMP** library (on Debian/Ubuntu systems: `sudo apt install libomp-dev`).
* Linux / macOS / WSL (Windows Subsystem for Linux) environment.

## Compilation
Compile the program with the `-O3` optimization flag, OpenMP enabled, and POSIX threads linked. Run the following command in your terminal:

```bash
g++ -O3 -std=c++17 -fopenmp -lpthread kod.cpp -o simulation
