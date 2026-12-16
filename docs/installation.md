# Installation

## Prerequisites

- Python 3 (`numpy`, `scipy`, `ase`)
- `gfortran`, `g++` (C++17 + OpenMP)
- Optional CUDA toolkit (`nvcc`) for `'gpu'` and `'hybrid'` execution

## Build Commands

=== "CPU (OpenMP)"

    ```bash
    ./install.sh --test
    ```

=== "CUDA + OpenMP"

    ```bash
    ./install.sh --cuda --test
    ```

=== "Custom Python + Pip"

    ```bash
    PYTHON=/path/to/python ./install.sh --cuda --pip --test
    ```
