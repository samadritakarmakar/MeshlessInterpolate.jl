module MeshlessInterpolate
using LinearAlgebra, Plots

include("rbf.jl")

#From rbf.jl
export Rbf, createSpecimen, addSpecimen
export gaussian, multiQuadratic, inverseQuadratic, inverseMultiQuadratic, polyharmonic, mixed
export getOptimizedGaussianShapeParameter
export getDistance, generateRbfMatrix, generateRbf, interpolateRbf, plotRbf

end # module
