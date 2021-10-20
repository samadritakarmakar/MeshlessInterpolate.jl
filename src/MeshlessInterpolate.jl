module MeshlessInterpolate
using LinearAlgebra, Plots

include("rbf.jl")
include("interface.jl")


#From rbf.jl
export Rbf, createSpecimen, addSpecimen
export gaussian, multiQuadratic, inverseQuadratic, inverseMultiQuadratic, polyharmonic, mixed
export getOptimizedGaussianShapeParameter
export getDistance, generateRbfMatrix, generateRbf, interpolateRbf, plotRbf
#From interface.jl
export InterfaceRbf
#From polynomial.jl
export buildLinePolynomial, buildTetPolynomial, buildTetPolynomial, getPolynomial
end # module
