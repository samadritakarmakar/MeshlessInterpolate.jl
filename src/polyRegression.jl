#include("polynomial.jl")

function getSamplePolynomial(samplePoints::AbstractVector{Float64}, order::Int64)
    return getPolynomial(samplePoints', order)
end

function getSamplePolynomial(samplePoints::AbstractMatrix{Float64}, order::Int64)
    return getPolynomial(samplePoints, order)
end

function getModelCoeffMatrix(samples::AbstractVecOrMat{Float64}, samplePoints::AbstractVecOrMat{Float64}, order::Int64)
    return getSamplePolynomial(samplePoints, order)\samples
end

function getPolyRegressionOutput(newPoints::AbstractVecOrMat{Float64}, coeffMatrix::AbstractVecOrMat{Float64}, order::Int64)
    return getSamplePolynomial(newPoints, order)*coeffMatrix
end