# One-Step and Two-Step Block Methods for the Solutions of Third-Order Nonlinear Singular Boundary Value Problems of the Lane-Emden-Fowler type

This repository contains Wolfram Mathematica notebooks for the symbolic derivation, local truncation error (LTE) analysis, zero-stability verification, and linear stability analysis of continuous hybrid block methods designed for third-order nonlinear boundary value problems (BVPs), such as third-order Lane–Emden–Fowler equations:

$$y'''(x) = f\big(x, y(x), y'(x), y''(x)\big)$$

---

## Overview of the Methods

Both notebooks construct continuous polynomial approximations $Y(x)$ via interpolation and collocation on a step of size $h$, evaluate the continuous scheme and its derivatives at grid and off-grid (intra-step) points to form discrete block formulas, and analyze the theoretical properties of the resulting methods.

### 1. One-Step Block Method (`One step - (Problem 1).nb`)
* **Grid & Off-Grid Points:** $x_n$, $x_{n+1/2} = x_n + \frac{h}{2}$, and $x_{n+1} = x_n + h$.
* **Basis Polynomial:** Degree $5$ polynomial ($6$ unknown coefficients $a_0, \dots, a_5$).
* **Interpolation Conditions ($i = 3$):**
  * $Y(x_n) = y_n$
  * $Y'(x_n) = y'_n$
  * $Y''(x_n) = y''_n$
* **Collocation Conditions ($c = 3$):**
  * $Y'''(x_n) = f_n$
  * $Y'''(x_{n+1/2}) = f_{n+1/2}$
  * $Y'''(x_{n+1}) = f_{n+1}$
* **Discrete Block Outputs:** Produces simultaneous approximations for $y_{n+1/2}, y_{n+1}, y'_{n+1/2}, y'_{n+1}, y''_{n+1/2},$ and $y''_{n+1}$.
* **Leading LTE:** $\mathcal{O}(h^6)$ for $y_{n+1/2}$ and $y_{n+1}$ (with leading coefficients $\frac{1}{9216} y^{(6)}(x_n)$ and $\frac{1}{1440} y^{(6)}(x_n)$, respectively).

### 2. Two-Step Hybrid Block Method (`Two step - (Problem 1).nb`)
* **Grid & Off-Grid Points:** Extends the stencil across two steps ($x_n$ to $x_{n+2}$) using intermediate grid and/or hybrid points (such as $x_{n+1/2}, x_{n+1}, x_{n+3/2}, x_{n+2}$).
* **Basis Polynomial:** Higher-degree power series matching the total number of interpolation ($i = 3$ at $x_n$) and collocation ($c$ points across $[x_n, x_{n+2}]$) conditions.
* **Discrete Block Outputs:** Generates simultaneous approximations for $y$, $y'$, and $y''$ at all interior and endpoint nodes over $[x_n, x_{n+2}]$ in a single block application.
* **Leading LTE & Convergence:** Achieves higher algebraic order than the one-step formulation while preserving zero-stability.

---

## Notebook Workflow Structure

Each Mathematica notebook is organized into sequential verification sections:

1. **Symbolic Setup & Polynomial Ansatz:** Defines the power series basis $Y(x) = \sum_{k=0}^{d} a_k x^k$ and clears prior symbolic definitions.
2. **Interpolation & Collocation System:** Solves the linear system $A\mathbf{a} = \mathbf{b}$ for the basis coefficients in terms of $y_n, y'_n, y''_n$ and the collocation values $f_{n+r}$.
3. **Continuous Scheme ($Y_{\text{con}}$):** Substitutes the solved coefficients back into $Y(x)$ using the normalized variable $t = \frac{x - x_n}{h}$ to obtain the continuous representation and its first two derivatives.
4. **Discrete Block Formulas:** Evaluates $Y_{\text{con}}(t)$, $Y'_{\text{con}}(t)$, and $Y''_{\text{con}}(t)$ at the intra-step and endpoint nodes.
5. **Local Truncation Error (LTE) & Order Verification:** Expands the discrete formulas via Taylor series around $x_n$ to extract the principal error constants and verify the order of accuracy.
6. **Zero-Stability Analysis:** Constructs the matrix difference equation $A^{(0)} \mathbf{Y}_{m+1} = A^{(1)} \mathbf{Y}_m$ as $h \to 0$ and computes $\rho(\lambda) = \det(\lambda A^{(0)} - A^{(1)}) = 0$ to verify that all roots satisfy $|\lambda_j| \le 1$ with simple roots on $|\lambda_j| = 1$.
7. **Linear Stability Analysis:** Applies the block scheme to the test equation $y''' = \lambda^3 y$ (with $z = \lambda h$), derives the amplification matrix $M(z)$, and evaluates the spectral radius $\rho(M(z))$ along the real and imaginary axes.

---

## Requirements & Usage

### Prerequisites
* **Wolfram Mathematica** (version 12.0 or later recommended).

### Running the Notebooks
1. Open `one step - (Problem 1).nb` or `Two step - (Problem 1).nb` in Wolfram Mathematica.
2. Ensure a clean kernel state (`Quit[]` or **Evaluation → Quit Kernel**).
3. Run the cells sequentially from top to bottom (**Evaluation → Evaluate Notebook**) so symbolic substitutions (`t`, `h`, `x_n`, and `half`) evaluate in order.
4. *(Optional)* To apply the derived block formulas to a specific nonlinear BVP on $[a, b]$:
   * Partition $[a, b]$ into $N$ blocks of step size $h$.
   * Assemble the discrete equations across all blocks together with the three boundary conditions (e.g., at $x = a$ and $x = b$).
   * Solve the resulting nonlinear algebraic system using `FindRoot` (with Newton's method).

---

## Repository Contents

```text
├── One step - (Problem 1).nb        # Derivation and analysis of the 1-step block method
├── Two step - (Problem 1).nb        # Derivation and analysis of the 2-step hybrid block method
├── README.md        # Project documentation
└── .gitignore       # Ignore rules for temporary Mathematica and OS files
```
