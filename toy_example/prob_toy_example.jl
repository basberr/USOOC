# Problem definition and parameters
@kwdef mutable struct Params 

    # Dimensions of the problem
    nx = 1 # dim of physical system's state
    nc = (nx * (nx + 1)) ÷ 2 # dim of covariance state
    nu = 2 # dim of control
    nw = 1 # dim of internal noise
    nξ = 1 # dim of external noise 
    nd = nx * nξ  # dim of cross-covariance
    nz = nx + nc + nd # total augmented dimension

    # External disturbance
    αprev = 0.0
    α = 0.0
    pert = 1 # magnitude 
    μ = α # mean of random variable ξ
    Σ = α*(1-α) # variance of random variable ξ

    # Optimal control problem specification
    T = 5.0  # Number of seconds
    Tmin = T
    Tmax = T
    N = 501  # Number of time steps

    # Multiplicative noise
    σₘ =  0.0

    # Default time step and time vector
    Δt = T / (N - 1)
    ts = collect(0:Δt:T)

    # Bounds on u
    umin = [-20, 0]
    umax = [ 20, 20]

    # Bounds on states
    xmin = [-10, -10]
    xmax = [ 10,  10]
    cmin = -ones(nc)
    cmax =  ones(nc)
    dmin = -ones(nd)
    dmax =  ones(nd)
    zmin = vcat(xmin, cmin, dmin)
    zmax = vcat(xmax, cmax, dmax)

    # Initial & final states
    xini = [0]
    ϵmin = eps()^0.25 # minimal diag. elements of Cholesky factor
    Pini =  ϵmin^2 * diagm(ones(nx)) 
    cini = !iszero(Pini) ? vech(cholesky(Pini).L) : zeros(nc)
    dini = zeros(nd)   
    zini = vcat(xini, cini, dini)
    xend = [0]  

    # Reference trajectory, if any
    xᵣ = (t,tf) -> zeros(nx)

    # Costs
    r = 1 # rescaling of the cost
    R = eye(nu)
    qvar = 1e4
    Q  = diagm([qvar])
    Qf = diagm([qvar])

    # Solution - to be filled later
    sol = nothing

end

function dynamics(x, u, t, ξ, p; xᵣ = zeros(size(x))) 
    # dx = f(x,u,t;ξ)dt + G(x,u,t)dW
    
    (; nx, nw, pert, σₘ) = p

    # Define system's dynamics
    f = zeros(typeof(t), nx)
    f[1] = u[1] - u[2] * (x[1]-xᵣ[1]) + pert * ξ[1] 

    # Diffusion term
    G = zeros(typeof(t), nx, nw)  
    G[1] = [σₘ, σₘ]' * u

    return f, G
end

function costs(x, c, u, t, ξ, p ;  xᵣ = nothing)

    (; Q, Qf, R, r) = p

    P = unvech(c)*unvech(c)'

    ℓ = r * ((x-xᵣ)' * Q * (x-xᵣ) + tr(Q*P) + u'*R*u)
    ϕ = r * ((x-xᵣ)' * Qf * (x-xᵣ) + tr(Qf*P))

    return ℓ, ϕ

end