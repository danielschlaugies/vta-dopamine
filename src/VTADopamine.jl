module VTADopamine

include("parameters.jl")
include("equations.jl")
include("glu_spikes.jl")
include("utils.jl")
include("small_network.jl")

include("da_intrinsic.jl")

export Parameters
export Equations
export Glu
export Utils
export SmallNetwork
export DAIntrinsic

end