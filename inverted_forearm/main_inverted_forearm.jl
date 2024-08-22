""" 
Figure 2
USOOC solution for an inverted forearm stabilization task under uncertainty
"""

import Symbolics
using JuMP, Ipopt
#import HSL_jll # alternative dependency for Ipopt.jl for faster resolution
using LinearAlgebra, Interpolations, SpecialFunctions
using Statistics, Distributions
using JLD2
using CairoMakie, ColorSchemes
using LaTeXStrings, Latexify
using ChebyshevApprox

#----------- Problem definition
problem = "inverted_forearm"

include("../utils.jl")
include("../solve_usooc.jl")
include("prob_$(problem).jl") # include the dynamics for this problem

#----------- Solve instances of the problem
npoints = 11
domain = [0.0,1.0]
listnodes = nodes(npoints,:chebyshev_extrema,domain)
listα = reverse(listnodes.points) # non-uniform grid
listp = [] # container for solutions
αprev=[0.0]

for (i, α) ∈ enumerate(listα)

    println("$i. Computing solution for α = " * string(round(α, digits=2)) )
    p = Params(α = α, αprev = αprev[1]) # create struct for the problem
    αprev .= α
    @time p.sol = solve_usooc(p; problem = problem, save_iniguess = false)    
    push!(listp, p)
    
end

#----------- Create figure
include("fig_$(problem).jl")