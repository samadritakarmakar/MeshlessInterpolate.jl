module MeshlessInterpolate
using LinearAlgebra, ForwardDiff

include("polynomial.jl")
include("rbf.jl")
include("interface.jl")
include("loocv.jl")
include("polyRegression.jl")

#From rbf.jl
export Rbf, createSpecimen, addSpecimen
export gaussian, multiQuadratic, inverseQuadratic, inverseMultiQuadratic, polyharmonic, mixed
export wendland_1_0, wendland_2_0, wendland_4_0, wendland_6_0
export getOptimizedGaussianShapeParameter
export getDistance, generateRbfMatrix, generateRbf, interpolateRbf#, plotRbf
export generateRbfRowForPoint, generateGradRbfRowForPoint
#From interface.jl
export InterfaceRbf
#From polynomial.jl
export buildLinePolynomial, buildTetPolynomial, buildTetPolynomial, getPolynomial
export getPolynomialJacobian
#From loocv.jl
export loocv
#From polyRegression
export getSpecimenPolynomial, getModelCoeffMatrix, getRidgeModelCoeffMatrix, getPolyRegressionOutput
export getWeightedModelCoeffMatrix, getLinearWeighetedLsConstrainedCoeffs
end # module
