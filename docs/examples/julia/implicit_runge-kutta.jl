#
#     MIT No Attribution
#
#     Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl, KU Leuven.
#
#     Permission is hereby granted, free of charge, to any person obtaining a copy of this
#     software and associated documentation files (the "Software"), to deal in the Software
#     without restriction, including without limitation the rights to use, copy, modify,
#     merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
#     permit persons to whom the Software is furnished to do so.
#
#     THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
#     INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
#     PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
#     HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
#     OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#     SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#
#
# Construct a fixed-step implicit Runge-Kutta (collocation) integrator by hand,
# using a newton rootfinder to solve the collocation equations, and compare its
# forward/adjoint sensitivities (via factory) with those of the cvodes integrator.
import CasADiNative as ca

# End time
tf = 10.0

# Dimensions
nx = 3
np = 1

# Declare variables
x = ca.SX.sym("x", nx)   # state
p = ca.SX.sym("u", np)   # control

# ODE right hand side function
ode = [(1 - x[2] * x[2]) * x[1] - x[2] + p;
       x[1];
       x[1] * x[1] + x[2] * x[2] + p * p]
dae = Dict("x" => x, "p" => p, "ode" => ode)
f = ca.Function("f", [x, p], [ode])

# Number of finite elements
n = 100

# Size of the finite elements
h = tf / n

# Degree of interpolating polynomial
d = 4

# Choose collocation points
tau_root = [0; ca.collocation_points(d, "legendre")]

# Coefficients of the collocation equation
C = zeros(d + 1, d + 1)

# Coefficients of the continuity equation
D = zeros(d + 1)

# Dimensionless time inside one control interval
tau = ca.SX.sym("tau")

# For all collocation points
for j in 1:d + 1
    # Construct Lagrange polynomials to get the polynomial basis at the collocation point
    L = 1
    for r in 1:d + 1
        if r != j
            L *= (tau - tau_root[r]) / (tau_root[j] - tau_root[r])
        end
    end

    # Evaluate the polynomial at the final time to get the coefficients of the continuity equation
    lfcn = ca.Function("lfcn", [tau], [L])
    D[j] = Float64(lfcn(1.0))

    # Evaluate the time derivative of the polynomial at all collocation points to get the coefficients of the continuity equation
    tfcn = ca.Function("tfcn", [tau], [ca.tangent(L, tau)])
    for r in 1:d + 1
        C[j, r] = Float64(tfcn(tau_root[r]))
    end
end

# Total number of variables for one finite element
X0 = ca.MX.sym("X0", nx)
P = ca.MX.sym("P", np)
V = ca.MX.sym("V", d * nx)

# Get the state at each collocation point
X = [[X0]; ca.vertsplit(V, [r * nx for r in 0:d])]

# Get the collocation equations (that define V)
V_eq = ca.MX[]
for j in 2:d + 1
    # Expression for the state derivative at the collocation point
    xp_j = 0
    for r in 1:d + 1
        xp_j += C[r, j] * X[r]
    end

    # Append collocation equations
    f_j = f(X[j], P)
    push!(V_eq, h * f_j - xp_j)
end

# Concatenate constraints
V_eq = vcat(V_eq...)

# Root-finding function, implicitly defines V as a function of X0 and P
vfcn = ca.Function("vfcn", [V, X0, P], [V_eq])

# Convert to SX to decrease overhead
vfcn_sx = vfcn.expand()

# Create a implicit function instance to solve the system of equations
ifcn = ca.rootfinder("ifcn", "newton", vfcn_sx)
V = ifcn(ca.MX(), X0, P)
X = [r == 1 ? X0 : V[(r - 2) * nx + 1:(r - 1) * nx] for r in 1:d + 1]

# Get an expression for the state at the end of the finite element
XF = 0
for r in 1:d + 1
    global XF += D[r] * X[r]
end

# Get the discrete time dynamics
F = ca.Function("F", [X0, P], [XF])

# Do this iteratively for all finite elements
X = X0
for i in 1:n
    global X = F(X, P)
end

# Fixed-step integrator
irk_integrator = ca.Function("irk_integrator", Dict("x0" => X0, "p" => P, "xf" => X),
                             ca.integrator_in(), ca.integrator_out())

# Create a convensional integrator for reference
ref_integrator = ca.integrator("ref_integrator", "cvodes", dae, 0, tf)

# Test values
x0_val = [0, 1, 0]
p_val = 0.2

# Make sure that both integrators give consistent results
for F in (irk_integrator, ref_integrator)
    println("-------")
    println("Testing ", F.name())
    println("-------")

    # Generate a new function that calculates forward and reverse directional derivatives
    dF = F.factory("dF", ["x0", "p", "fwd:x0", "fwd:p", "adj:xf"],
                         ["xf", "fwd:xf", "adj:x0", "adj:p"])

    # Integrate: forward sensitivity analysis seeding p and x0[1], adjoint seeding xf[3]
    res = dF(x0 = x0_val, p = p_val, fwd_x0 = [1, 0, 0], fwd_p = 1, adj_xf = [0, 0, 1])

    # Get the nondifferentiated results
    println("xf = ", res["xf"])

    # Get the forward sensitivities
    println("d(xf)/d(p)+d(xf)/d(x0[1]) = ", res["fwd_xf"])

    # Get the adjoint sensitivities
    println("d(xf[3])/d(x0) = ", res["adj_x0"])
    println("d(xf[3])/d(p) = ", res["adj_p"])
end
