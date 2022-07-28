module MeshlessInterpolate
using LinearAlgebra, Plots

include("polynomial.jl")
include("rbf.jl")
include("interface.jl")
include("loocv.jl")
include("polyRegression.jl")

#From rbf.jl
export Rbf, createSpecimen, addSpecimen
export gaussian, multiQuadratic, inverseQuadratic, inverseMultiQuadratic, polyharmonic, mixed
export getOptimizedGaussianShapeParameter
export getDistance, generateRbfMatrix, generateRbf, interpolateRbf, plotRbf
#From interface.jl
export InterfaceRbf
#From polynomial.jl
export buildLinePolynomial, buildTetPolynomial, buildTetPolynomial, getPolynomial
#From loocv.jl
export loocv
#From polyRegression
export getSpecimenPolynomial, getModelCoeffMatrix, getRidgeModelCoeffMatrix, getPolyRegressionOutput
export getWeightedModelCoeffMatrix
end # module
