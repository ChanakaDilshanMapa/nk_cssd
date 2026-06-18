module nk_ccsd

using TensorOperations
using NPZ
using LinearAlgebra

include("rccsd.jl")
include("nk.jl")
include("prep.jl")
include("preconditioners.jl")

end 

