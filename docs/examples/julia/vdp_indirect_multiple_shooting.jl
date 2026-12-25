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
# Indirect (Pontryagin) method for the Van der Pol OCP: form the Hamiltonian,
# eliminate the control by its analytic minimizer, integrate the augmented
# state/costate ODE with cvodes, and solve the two-point boundary value problem
# with a multiple-shooting rootfinder (nlpsol/ipopt, or newton/kinsol).
import CasADiNative as ca

# Declare variables (use simple, efficiently evaluated expressions)
x0 = ca.SX.sym("x0"); x1 = ca.SX.sym("x1")
x = [x0; x1]

# Control
u = ca.SX.sym("u")

# ODE right hand side
xdot = [(1 - x1 * x1) * x0 - x1 + u; x0]

# Lagrangian
L = x0 * x0 + x1 * x1 + u * u

# Costate
lam = ca.SX.sym("lam", 2)

# Hamiltonian function
H = ca.dot(lam, xdot) + L

# Costate equations
ldot = -ca.gradient(H, x)

## The control must minimize the Hamiltonian, which is:
println("Hamiltonian: ", H)

# H is of a convex quadratic form in u: H = u*u + p*u + q, let's get the coefficient p
p = ca.gradient(H, u)     # this gives us 2*u + p
p = ca.substitute(p, u, 0) # replace u with zero: gives us p

# H's unconstrained minimizer is: u = -p/2
u_opt = -p / 2

# We must constrain u to the interval [-0.75, 1.0], convexity of H ensures that the optimum is obtain at the bound when u_opt is outside the interval
u_opt = ca.fmin(u_opt, 1.0)
u_opt = ca.fmax(u_opt, -0.75)
println("optimal control: ", u_opt)

# Augment f with lam_dot and substitute in the value for the optimal control
f = [xdot; ldot]
f = ca.substitute(f, u, u_opt)

# Function for obtaining the optimal control from the augmented state
u_fcn = ca.Function("ufcn", [[x; lam]], [u_opt])

# Formulate the DAE
dae = Dict("x" => [x; lam], "ode" => f)

# Augmented DAE state dimension
nX = 4

# End time
tf = 10.0

# Number of shooting nodes
num_nodes = 20

# Create an integrator (CVodes)
iopts = Dict("abstol" => 1e-8, # abs. tolerance
             "reltol" => 1e-8) # rel. tolerance
I = ca.integrator("I", "cvodes", dae, 0, tf / num_nodes, iopts)

# Variables in the root finding problem
X = ca.MX.sym("X", nX, num_nodes + 1)

# Formulate the root finding problem
G = ca.MX[]
push!(G, X[1:2, 1] - [0, 1]) # states fixed, costates free at initial time
for k in 1:num_nodes
    XF = I(x0 = X[:, k])["xf"]
    push!(G, XF - X[:, k + 1])
end
push!(G, X[3:4, num_nodes + 1] - [0, 0]) # costates fixed, states free at final time

# Terminal constraints: lam = 0
rfp = Dict("x" => ca.vec(X), "g" => vcat(G...))

# Select a solver for the root-finding problem
Solver = "nlpsol"
#Solver = "newton"
#Solver = "kinsol"

# Solver options
opts = Dict{String,Any}()
if Solver == "nlpsol"
    opts["nlpsol"] = "ipopt"
    opts["nlpsol_options"] = Dict("ipopt.hessian_approximation" => "limited-memory")
elseif Solver == "newton"
    opts["linear_solver"] = "csparse"
elseif Solver == "kinsol"
    opts["linear_solver_type"] = "user_defined"
    opts["linear_solver"] = "csparse"
    opts["max_newton_step"] = 1000
end

# Allocate a solver
solver = ca.rootfinder("solver", Solver, rfp, opts)

# Solve the problem
X_sol = solver(x0 = 0)["x"]

# Time grid for visualization
tgrid = range(0, tf, length = 100)

# Simulator to get optimal state and control trajectories
simulator = ca.integrator("simulator", "cvodes", dae, 0, tgrid)

# Simulate to get the trajectories
sol = simulator(x0 = X_sol[1:4])["xf"]

# Calculate the optimal control
u_opt = u_fcn(sol)

println("x trajectory = ", sol[1, :])
println("y trajectory = ", sol[2, :])
println("u trajectory = ", u_opt)
