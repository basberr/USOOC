# Installation

You can run the codes by downloading and installing Julia.

Visit and follow the instructions at https://julialang.org/

We advise you to use VScode with the Julia extension.

Then you can:

1. Navigate to the USOOC folder

2. Run the following in the Julia REPL:

```julia
julia> using Pkg; Pkg.activate("."); Pkg.instantiate()
``` 

This will activate and instantiate all the required dependencies for the USOOC environment.

3. Run the main function of each subfolder to generate the figure for the different examples

N.B.: 
- be sure that you run codes in USOOC environment.
- restart the Julia REPL when switching between examples
