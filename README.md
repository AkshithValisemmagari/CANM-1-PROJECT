# CANM-I Project — Numerical Methods: Polynomial Interpolation, Approximation & Root Finding

> **Theory & mathematical discussion** → `canm_project_report.pdf`
> **This README** → code structure, data flow, and how to run.

---

## Table of Contents

[#table-of-contents](#table-of-contents)

- [How to Run](#how-to-run)
- [Main Pipeline](#main-pipeline)
- [Project Structure](#project-structure)
- [Core Components](#core-components)
  * [Interpolation — Newton Divided Difference](#interpolation--newton-divided-difference)
  * [Interpolation — Newton Forward Difference](#interpolation--newton-forward-difference)
  * [Chebyshev Polynomial Approximation](#chebyshev-polynomial-approximation)
  * [Root Finding](#root-finding)
  * [Evaluation Utilities](#evaluation-utilities)
  * [Shared Utilities](#shared-utilities)
- [Visualisation Scripts](#visualisation-scripts)
- [Notes](#notes)

---

## Overview

[#overview](#overview)

This project implements and compares multiple numerical methods for polynomial interpolation, least-squares approximation, and root finding, applied to the dataset `data.csv` (function: `sin(5x)` sampled at 25 equally spaced nodes on `[-1, 1]`).

**Methods implemented:**

| Category | Methods |
|---|---|
| Interpolation | Newton Divided Difference, Newton Forward Difference |
| Approximation | Chebyshev Least Squares via Normal Equations, Gradient Descent, QR (Householder) |
| Root Finding | Newton-Raphson, Secant Method (applied to `P′(x) = 0`) |

---

## How to Run

[#how-to-run](#how-to-run)

### 1. Compile & Run the Main Program

[#1-compile--run-the-main-program](#1-compile--run-the-main-program)

```bash
g++ -O2 -o main main.cpp
./main
```

When prompted, select the Chebyshev fitting method:

```
Choose Chebyshev Method:
1. QR Method
2. Normal Equations
3. Gradient Descent
Enter Your choice: _
```

This will:
- Build the Newton divided difference interpolant (degree 24)
- Build the chosen Chebyshev approximant (degree 12)
- Find roots of `P′(x)` using both Newton-Raphson and Secant
- Write all output CSVs
- Automatically launch `interpolation_gradient.py` for plots

### 2. Generate Convergence Analysis Plots

[#2-generate-convergence-analysis-plots](#2-generate-convergence-analysis-plots)

Compile and run the convergence analysis binary (inside `convergence_analysis_for_roots/`), then run the plot script:

```bash
g++ -O2 -o err_anal err_anal_secant_newton.cpp
./err_anal
python3 conv_anal_secant_newton.py
```

### 3. Generate Chebyshev Comparison Plots

[#3-generate-chebyshev-comparison-plots](#3-generate-chebyshev-comparison-plots)

```bash
python3 compare_chebyshev.py        # run from inside cheby_comparision/
```

### 4. Generate Degree vs RMS Error Plot

[#4-generate-degree-vs-rms-error-plot](#4-generate-degree-vs-rms-error-plot)

```bash
python3 degree_vs_rms_plot.py       # run from inside degree_vs_rms/
```

---

## Main Pipeline

[#main-pipeline](#main-pipeline)

**File:** `main.cpp`

```
1. Read data              →  data.csv  (x, y pairs, header skipped)
2. Newton interpolation   →  newton_divided_difference(x, y)
                              └─ exports polynomial_coefficients.csv
                              └─ runs root finding on P′(x)
3. User selects method    →  QR / Normal Equations / Gradient Descent
4. Chebyshev approx       →  chebyshev_householder / Chebyshev_Using_Normal_Equation / Chebyshev_Using_Gradient_descent
                              └─ exports respective coefficient CSV
                              └─ runs root finding on P′(x)
5. Generate comparison    →  600 dense evaluation points written to comparison.csv
6. Generate node errors   →  25 original node evaluations written to comparision_25.csv
7. Launch visualisation   →  python3 interpolation_gradient.py (auto)
```

---

## Project Structure

[#project-structure](#project-structure)

```
.
├── main.cpp                                              # Main pipeline
├── newton.h                                              # Newton divided difference interpolation
├── newton_forward_difference.cpp                         # Newton forward difference (equally spaced)
├── Cheby_normal.h                                        # Chebyshev via Normal Equations
├── Cheby_gradient.h                                      # Chebyshev via Gradient Descent
├── qr.h                                                  # Chebyshev via Householder QR
├── NR_Secant.h                                           # Newton-Raphson & Secant root finders
├── evaluate.h                                            # Polynomial evaluation (Horner, Clenshaw, Newton)
├── utils.h                                               # Shared utilities (scaling, Chebyshev recurrence, basis conversion)
│
├── interpolation_gradient.py                             # Plots: absolute error, RMS, gradient error, nodes scatter
├── conv_anal_secant_newton.py                            # Plots: convergence order & successive error
├── degree_vs_rms_plot.py                                 # Plot: Chebyshev degree vs Max/RMS error
│
├── data.csv                                              # Input dataset (x, y)
│
├── Chebyshev_using_gradient_descent_polynomial_coefficients.csv   # Output: Gradient Descent coefficients
├── Chebyshev_using_normal_equation_polynomial_coefficients.csv    # Output: Normal Equation coefficients
│
└── canm_project_report.pdf                               # Full project report (IIT Hyderabad, Group 2)
```

---

## Core Components

[#core-components](#core-components)

### Interpolation — Newton Divided Difference

[#interpolation--newton-divided-difference](#interpolation--newton-divided-difference)

**File:** `newton.h`

Constructs the interpolating polynomial of degree 24 through all 25 data points using divided differences. Internally converts from Newton form to standard power basis for root finding and export.

| Function | Description |
|---|---|
| `newton_divided_difference(x, y)` | Builds divided difference table, converts to standard form, runs root finding, exports `polynomial_coefficients.csv` |

**Complexity:** O(n²) for table construction.

---

### Interpolation — Newton Forward Difference

[#interpolation--newton-forward-difference](#interpolation--newton-forward-difference)

**File:** `newton_forward_difference.cpp`

Specialized for equally spaced nodes. Computes forward differences and converts directly to the standard power basis. Produces the **same unique polynomial** as the divided difference method (verified in the report).

| Function | Description |
|---|---|
| `forward_difference(x, y)` | Builds forward difference table, converts to standard form |

---

### Chebyshev Polynomial Approximation

[#chebyshev-polynomial-approximation](#chebyshev-polynomial-approximation)

All three methods approximate the data in a least-squares sense using degree `d = 12` (configurable in `main.cpp`), expressed in the Chebyshev basis `{T₀, T₁, ..., T_d}`.

**Domain scaling:** Data `x ∈ [a, b]` is mapped to `x̃ ∈ [-1, 1]` via `scale_to_chebyshev(x, a, b)` before fitting.

**Coefficient output:** All methods convert final Chebyshev coefficients → standard power basis → original `x` domain before export.

#### Normal Equations (`Cheby_normal.h`)

Solves `(AᵀA)c = Aᵀy` using Gaussian elimination with partial pivoting.

| Function | Description |
|---|---|
| `Chebyshev_Polynomial_Approximation(x, y, c, d)` | Builds design matrix `A`, solves normal equations |
| `Chebyshev_Using_Normal_Equation(x, y, degree)` | Orchestrates scaling, fitting, conversion, root finding, export |

**Output:** `Chebyshev_using_normal_equation_polynomial_coefficients.csv`

#### Gradient Descent (`Cheby_gradient.h`)

Minimizes the mean squared error `J(c) = (1/2N) Σ (P(xᵢ) − yᵢ)²` iteratively.

| Parameter | Value |
|---|---|
| Learning rate `α` | `0.1` |
| Max iterations | `10,000` |
| Convergence tolerance `‖∇J‖` | `1e-12` |

| Function | Description |
|---|---|
| `Gradient_Descent(x, y, c, d, α, max_iter, tol)` | Iterative update with logged loss & gradient norm every 100 iterations |
| `Chebyshev_Using_Gradient_descent(x, y, degree)` | Orchestrates scaling, fitting, conversion, root finding, export |

**Output:** `Chebyshev_using_gradient_descent_polynomial_coefficients.csv`

#### QR Factorization — Householder (`qr.h`)

Most numerically stable method. Decomposes `A = QR` via Householder reflections without explicitly forming `AᵀA`, avoiding condition number squaring.

| Function | Description |
|---|---|
| `T(k, x)` | Evaluates `T_k(x)` via recurrence |
| `householderQR(A, b, m, n)` | In-place Householder QR factorization; transforms both `A` and `b` |
| `solveR(R, b, n)` | Back-substitution to solve `Rc = Q'b` |
| `chebyshev_householder(x, y, degree)` | Full pipeline: scale → QR → solve → convert → root find → export |

**Output:** `qr_polynomial_coefficients.csv`

---

### Root Finding

[#root-finding](#root-finding)

**File:** `NR_Secant.h`

Applied to the **derivative polynomial `P′(x)`** to find its roots (extrema of the fitted polynomial). Both methods scan `[a, b]` into 200 subintervals, detect sign changes, then refine each root.

| Method | Function | Notes |
|---|---|---|
| Newton-Raphson | `solveNewtonRaphson(x_guess, d_Coef)` | Uses `P′` and `P″`; quadratic convergence |
| Secant | `solveSecant(x0, x1, d_Coef)` | Derivative-free; superlinear convergence ≈ 1.618 |

| Helper | Description |
|---|---|
| `evaluate(x, coeff)` | Horner-like evaluation of a polynomial in standard form |
| `findAllRoots(a, b, steps, d_Coef, method)` | Scans for sign changes and collects all roots in `[a, b]` |
| `run_root_finding(coeff_standard, x)` | Runs both Newton-Raphson and Secant, prints results, writes `Newton_Raphson_Roots.csv` and `Secant_Roots.csv` |

**Roots found (for our dataset, `sin(5x)`, degree 12 Chebyshev):**

| Root | Newton-Raphson | Secant |
|---|---|---|
| 1 | −0.9424823149026370 | −0.9424823149026370 |
| 2 | −0.3141591286956197 | −0.3141591286956197 |
| 3 | +0.3141591286956197 | +0.3141591286956197 |
| 4 | +0.9424823149026374 | +0.9424823149026374 |

---

### Evaluation Utilities

[#evaluation-utilities](#evaluation-utilities)

**File:** `evaluate.h`

| Function | Description |
|---|---|
| `evaluate_chebyshev(x, c, a, b)` | Evaluates Chebyshev series using **Clenshaw's recurrence** (numerically stable) |
| `evaluate_standard(x, coeff)` | Evaluates standard power-basis polynomial using **Horner's method** |
| `evaluate_newton(xi, x_pts, coeffs)` | Evaluates polynomial in **Newton form** using nested multiplication |

Used in `main.cpp` to generate the dense comparison grid (600 points) written to `comparison.csv`.

---

### Shared Utilities

[#shared-utilities](#shared-utilities)

**File:** `utils.h`

| Function | Description |
|---|---|
| `scale_to_chebyshev(x, a, b)` | Maps `x ∈ [a, b]` → `x̃ ∈ [-1, 1]`: `x̃ = 2(x−a)/(b−a) − 1` |
| `convert_to_standard(c, d)` | Converts Chebyshev coefficient vector `c` to standard power basis via `T_k` recurrence |
| `convert_to_original_x(coeff, a, b)` | Applies inverse domain transform so polynomial is in terms of original `x` |
| `T_x_k(k, x)` | Evaluates `T_k(x)` using the three-term recurrence relation |

---

## Visualisation Scripts

[#visualisation-scripts](#visualisation-scripts)

### `interpolation_gradient.py`

Reads `comparison.csv`, `comparision_25.csv`, `newton_coeffs.csv`, `chebyshev_coeffs.csv`.

| Plot | Output File |
|---|---|
| Absolute error `\|P(x) − sin(5x)\|` (log scale) | `task4_1a_absolute_error.png` |
| Cumulative RMS error over `[-1, 1]` | `task4_1b_rms_error.png` |
| Max & RMS error bar comparison | `task4_1c_max_rms_comparison.png` |
| Gradient error `\|P′(x) − 5cos(5x)\|` | `task4_2_gradient_error.png` |
| Absolute error at 25 original nodes (scatter) | `task4_1d_nodes_scatter.png` |

### `conv_anal_secant_newton.py`

Reads the four convergence CSVs generated by `err_anal_secant_newton.cpp`.

| Plot | Output File |
|---|---|
| Successive error & convergence order (2×2 grid) | `convergence_plot.png` |

### `degree_vs_rms_plot.py`

Reads `degree{6,9,12,15,18,24}_sin.csv` from the `degree_vs_rms/` subfolder.

| Plot | Output File |
|---|---|
| Max & RMS error vs polynomial degree (log scale) | `chebyshev_error_vs_degree.png` |

---

## Notes

[#notes](#notes)

### Input Data Format

[#input-data-format](#input-data-format)

The input file is **hardcoded** as `data.csv` in `main.cpp`. To use a different dataset, update this line:

```cpp
ifstream file("data.csv");
```

`data.csv` must have a **header row** followed by rows of `x,y` pairs. The domain and scaling bounds `[a, b]` are computed automatically from `min(x)` and `max(x)`.

### Degree Selection

[#degree-selection](#degree-selection)

The Chebyshev approximation degree is set to `12` in `main.cpp`. Change the `degree` variable to experiment with other values. The `degree_vs_rms_plot.py` script studies degrees `{6, 9, 12, 15, 18, 24}`.

### Platform Note

[#platform-note](#platform-note)

`main.cpp` calls the Python visualisation script with a platform check:

```cpp
#ifdef _WIN32
    system("python interpolation_gradient.py");
#else
    system("arch -arm64 python3 interpolation_gradient.py");
#endif
```

Adjust the `#else` branch if you are on a non-Apple-Silicon Linux system (use `python3 interpolation_gradient.py`).

### Modularity

[#modularity](#modularity)

All numerical methods are self-contained header files and can be used independently:

- **Interpolation** methods take `vector<long double> x, y` → build and export polynomial
- **Root finding** takes a coefficient vector in standard form → scans domain and refines roots
- **Evaluation** functions are separated from fitting, enabling clean comparison pipelines
